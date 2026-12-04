"""Single-temperature binary adsorption from pure absolute isotherms.

Fugacity is in bar. Absolute loading and reduced spreading pressure are in
mol/kg. These independent fits use ordinary least squares in loading. Fitting
controls in the archived manuscript workflows can differ from these defaults.
"""

from dataclasses import dataclass, field
from functools import cached_property
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares
from scipy.special import expit, logsumexp


_METHODS = {
    "l": "langmuir", "langmuir": "langmuir",
    "dsl": "dsl", "dual_site_langmuir": "dsl",
    "t": "toth", "toth": "toth", "toth_wide": "toth_wide", "wider_toth": "toth_wide",
    "interpolated": "interpolated", "tabulated": "interpolated",
}
_PARAMETER_COUNTS = {"langmuir": 2, "dsl": 4, "toth": 3, "toth_wide": 3}

# A dual-site fit has one site if the pure-component data show one site: the two coverage curves (each divided by its
# capacity) differ by less than this fraction over the fitted fugacities, or one term gives less than this
# fraction of the loading at every fitted fugacity. Then the pure-component data do not fix how the capacity is split
# between the two sites, and the solver returns a split that depends on the numpy and scipy versions. The split
# changes the mixture loadings of the workflows that pair the sites of the two gases. See
# docs/models/site-models.md, "Two sites that the data do not separate".
SAME_SITE = 1e-3


def one_site(f, capacities, shapes, coverage):
    """Equal capacities and one shape if the data show one site, else None.

    capacities: (q1, q2). shapes: the shape parameters (affinity, ...) of each term. coverage(f, shape): the
    loading of a term divided by its capacity. Two terms with the same curve become two halves of their sum,
    with capacity-weighted shape parameters (this keeps the Henry constant q1 b1 + q2 b2 of a Langmuir pair).
    A term with a negligible loading is dropped, and the other term is split into two halves.
    """
    f = np.asarray(f, dtype=float)
    f = f[f > 0]
    s1, s2 = coverage(f, shapes[0]), coverage(f, shapes[1])
    scale = max(float(np.max(s1)), float(np.max(s2)))
    if scale > 0 and float(np.max(np.abs(s1 - s2))) < SAME_SITE * scale:
        total = capacities[0] + capacities[1]
        merged = tuple((capacities[0]*a + capacities[1]*b) / total for a, b in zip(*shapes))
        return total / 2, merged
    load1, load2 = capacities[0] * s1, capacities[1] * s2
    total = load1 + load2
    if np.all(load2 <= SAME_SITE * total):
        return capacities[0] / 2, tuple(shapes[0])
    if np.all(load1 <= SAME_SITE * total):
        return capacities[1] / 2, tuple(shapes[1])
    return None


def _name(value):
    return str(value).strip().lower().replace("-", "_").replace(" ", "_")


def _method(value):
    key = _name(value)
    if key not in _METHODS:
        raise ValueError(f"Unknown pure-component isotherm method: {value!r}")
    return _METHODS[key]


def _fugacity(value):
    f = float(value)
    if not math.isfinite(f) or f < 0:
        raise ValueError("Fugacity must be finite and nonnegative (bar).")
    return f


def _term_loading(log_f, capacity, affinity):
    return capacity * expit(math.log(affinity) + log_f)


def _toth_spreading(log_u, t):
    """Integral of the unit-capacity Toth isotherm with respect to log fugacity."""
    # Separate the Henry and saturated tails to keep quadrature accurate from
    # the dilute limit to pressures well above the experimental range.
    if t == 1:
        return float(np.logaddexp(0.0, log_u))
    if log_u < -36 / t:
        return math.exp(log_u)
    lo = min(-45.0, log_u - 45.0)
    hi = min(log_u, 36 / t)

    def uptake(v):
        return math.exp(-float(np.logaddexp(0.0, -t * v)) / t)

    # In the dilute regime scaling first avoids the absolute-error tolerance
    # overwhelming a small but positive spreading pressure.
    if log_u <= 0:
        scale = math.exp(log_u)
        if scale == 0:
            return 0.0

        def scaled_uptake(offset):
            return math.exp(offset - float(np.logaddexp(0.0, t * (log_u + offset))) / t)

        return scale * quad(scaled_uptake, -45, 0, epsabs=2e-13, epsrel=2e-12)[0]
    central = quad(uptake, lo, hi, epsabs=2e-13, epsrel=2e-12)[0]
    return central + log_u - hi if log_u > hi else central


@dataclass(frozen=True)
class FittedPure:
    """One gas at one temperature. DSL terms are sorted by decreasing affinity.

    Parameters are (q, b), (q_high, b_high, q_low, b_low), or (q, b, t).
    f_min and f_max are the first and last positive observed fugacities.
    Tabulated curves use straight lines from the origin to the last observation.
    """

    method: str
    parameters: tuple
    f_min: float
    f_max: float
    knots_f: tuple = field(default=(), repr=False)
    knots_q: tuple = field(default=(), repr=False)

    def __post_init__(self):
        method = _method(self.method)
        parameters = tuple(float(v) for v in self.parameters)
        lo, hi = float(self.f_min), float(self.f_max)
        if not (0 < lo < hi and math.isfinite(hi)):
            raise ValueError("The observed positive fugacity range must have two distinct limits.")
        if method == "interpolated":
            f, q = np.asarray(self.knots_f, dtype=float), np.asarray(self.knots_q, dtype=float)
            if (f.ndim != 1 or q.shape != f.shape or len(f) < 3 or parameters
                    or np.any(~np.isfinite(f)) or np.any(~np.isfinite(q))
                    or f[0] != 0 or q[0] != 0 or f[1] != lo or f[-1] != hi
                    or np.any(np.diff(f) <= 0) or np.any(np.diff(q) < 0) or q[-1] <= 0):
                raise ValueError("Interpolation requires an origin and increasing fugacities "
                                 "with finite, nondecreasing absolute loadings.")
            object.__setattr__(self, "knots_f", tuple(f))
            object.__setattr__(self, "knots_q", tuple(q))
        else:
            if len(parameters) != _PARAMETER_COUNTS[method] or any(
                    not math.isfinite(v) or v <= 0 for v in parameters):
                raise ValueError(f"Invalid positive parameters for {method}.")
            if method == "dsl" and parameters[1] < parameters[3]:
                parameters = parameters[2:] + parameters[:2]
        object.__setattr__(self, "method", method)
        object.__setattr__(self, "parameters", parameters)
        object.__setattr__(self, "f_min", lo)
        object.__setattr__(self, "f_max", hi)

    @cached_property
    def _table(self):
        if self.method != "interpolated":
            raise ValueError("Only interpolated isotherms have tabulated integrals.")
        p, q = np.asarray(self.knots_f), np.asarray(self.knots_q)
        slopes = np.diff(q) / np.diff(p)
        area = np.zeros(len(p), dtype=float)
        area[1] = q[1]
        for j in range(1, len(p) - 1):
            width = p[j + 1] - p[j]
            ratio = math.log1p(width / p[j])
            area[j + 1] = area[j] + q[j] * ratio + slopes[j] * (width - p[j] * ratio)
        return p, q, slopes, area

    def _table_value(self, log_f, spreading):
        if log_f > math.log(self.f_max) + 2e-13:
            raise ValueError("Fugacity exceeds the last tabulated pure-component isotherm point.")
        f = math.exp(min(log_f, math.log(self.f_max)))
        p, q, slopes, area = self._table
        j = min(int(np.searchsorted(p, f, side="right")) - 1, len(p) - 2)
        width = f - p[j]
        if not spreading or j == 0:
            return float(q[j] + slopes[j] * width)
        ratio = math.log1p(width / p[j])
        return float(area[j] + q[j] * ratio + slopes[j] * (width - p[j] * ratio))

    def _value(self, log_f, spreading=False):
        par = self.parameters
        if self.method == "interpolated":
            return self._table_value(log_f, spreading)
        if self.method.startswith("toth"):
            cap, affinity, t = par
            u = log_f + math.log(affinity)
            if spreading:
                return cap * _toth_spreading(u, t)
            return cap * math.exp(-float(np.logaddexp(0.0, -t * u)) / t)
        if spreading:
            return sum(q * float(np.logaddexp(0.0, math.log(b) + log_f))
                       for q, b in zip(par[::2], par[1::2]))
        return sum(_term_loading(log_f, q, b) for q, b in zip(par[::2], par[1::2]))

    def _evaluate(self, fugacity, spreading):
        f = np.asarray(fugacity, dtype=float)
        if np.any(~np.isfinite(f)) or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        if f.ndim == 0:
            return self._value(math.log(float(f)), spreading) if f else 0.0
        return np.fromiter((self._value(math.log(v), spreading) if v else 0.0
                            for v in f.flat), dtype=float, count=f.size).reshape(f.shape)

    def loading(self, fugacity_bar):
        """Pure-component loading in mol/kg for scalar or array fugacity in bar."""
        return self._evaluate(fugacity_bar, False)

    def spreading_pressure(self, fugacity_bar):
        """Reduced spreading pressure, integral of n(f) d ln(f), in mol/kg."""
        return self._evaluate(fugacity_bar, True)

    def _outside(self, log_f):
        return log_f < math.log(self.f_min) - 2e-12 or log_f > math.log(self.f_max) + 2e-12


def _initial_parameters(method, logp):
    # Coordinates are normalized by the largest loading and geometric midpoint
    # fugacity. Seeds cover low, middle and high parts of the pressure window.
    q25, q75 = np.quantile(logp, [.25, .75])
    if method == "dsl":
        for high, low in ((-q25, -q75), (-q25+1.5, -q75-1.5),
                          (-q25+2.5, -q75), (-q25, -q75-2.5)):
            for fraction in (.2, .5, .8):
                yield [math.log(1.2*fraction), high, math.log(1.2*(1-fraction)), low]
    else:
        for log_b in (-q25, 0., -q75):
            if method == "langmuir":
                yield [math.log(1.1), log_b]
            else:
                ts = (.4, .8, 1.) if method == "toth" else (.4, .9, 2.0, 4.)
                for t in ts:
                    yield [math.log(1.2), log_b, math.log(t)]


def fit_pure(method, f, q):
    """Fit a single pure-component isotherm at constant T using absolute-loading residuals.

    f is ideal-gas fugacity in bar and q is absolute uptake in mol/kg. Parametric
    fits retain repeated observations. Tabulation accepts repeated fugacities
    only when their loadings agree. No smoothing is applied to tabulated data.
    """
    method = _method(method)
    f, q = np.asarray(f, dtype=float), np.asarray(q, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or np.any(~np.isfinite(f))
            or np.any(~np.isfinite(q)) or np.any(f < 0) or np.any(q < 0)):
        raise ValueError("Pure-component data must be paired finite, nonnegative one-dimensional arrays.")
    if np.any(q[f == 0] != 0):
        raise ValueError("Absolute adsorption must vanish at zero fugacity.")
    positive = f > 0
    f, q = f[positive], q[positive]
    needed = _PARAMETER_COUNTS.get(method, 2)
    if len(np.unique(f)) < needed or not np.any(q > 0):
        raise ValueError(f"{method} needs at least {needed} distinct positive fugacities "
                         "and a positive loading.")
    order = np.argsort(f, kind="stable")
    f, q = f[order], q[order]
    if method == "interpolated":
        if np.any((np.diff(f) == 0) & (np.diff(q) != 0)):
            raise ValueError("Tabulation requires a single loading at each fugacity.")
        keep = np.r_[True, np.diff(f) > 0]
        return FittedPure(method, (), f[0], f[-1], tuple(np.r_[0., f[keep]]),
                          tuple(np.r_[0., q[keep]]))
    log_mid = .5 * (math.log(f[0]) + math.log(f[-1]))
    logp = np.log(f) - log_mid
    q_scale = float(q.max())
    target = q / q_scale
    b_limit = max(25., float(np.max(np.abs(logp))) + 6.)
    low = [-20., -b_limit]
    high = [15., b_limit]
    if method == "dsl":
        low, high = low * 2, high * 2
    if method.startswith("toth"):
        low.append(math.log(.1))
        high.append(math.log(1. if method == "toth" else 5.))

    def residual(theta):
        if method.startswith("toth"):
            u = theta[1] + logp
            t = math.exp(theta[2])
            pred = np.exp(theta[0] - np.logaddexp(0., -t*u) / t)
        else:
            pred = np.exp(theta[0]) * expit(theta[1]+logp)
            if method == "dsl":
                pred += np.exp(theta[2]) * expit(theta[3]+logp)
        return pred - target

    best = None
    for start in _initial_parameters(method, logp):
        start = np.clip(start, low, high)
        fit = least_squares(residual, start, bounds=(low, high), max_nfev=1400,
                            gtol=1e-12, ftol=1e-12, xtol=1e-12)
        if fit.success and (best is None or fit.cost < best.cost):
            best = fit
    if best is None:
        raise RuntimeError(f"No {method} fit converged for the supplied pure-component isotherm.")
    theta = best.x.copy()
    theta[0] += math.log(q_scale)
    theta[1] -= log_mid
    if method == "dsl":
        theta[2] += math.log(q_scale)
        theta[3] -= log_mid
    parameters = tuple(np.exp(theta))
    if method == "dsl":
        q1, b1, q2, b2 = parameters
        single = one_site(f, (q1, q2), ((b1,), (b2,)), lambda x, shape: shape[0]*x/(1 + shape[0]*x))
        if single is not None:
            half, (b,) = single
            parameters = (half, b, half, b)
    return FittedPure(method, parameters, f[0], f[-1])


def _iast(a, b, fa, fb):
    # Let s=log(x_A/x_B). Equal spreading pressure is then a monotone scalar
    # equation. Working in log fugacity keeps trace adsorbates representable.
    la, lb = math.log(fa), math.log(fb)

    def pure_logs(s):
        return la + np.logaddexp(0., -s), lb + np.logaddexp(0., s)

    def difference(s):
        pa, pb = pure_logs(s)
        return a._value(pa, True) - b._value(pb, True)

    # A tabulated curve has no defined right tail beyond its last observed knot.
    # Restrict x before the solve instead of extrapolating its spreading pressure.
    lower, upper = -math.inf, math.inf
    if a.method == "interpolated":
        if fa >= a.f_max:
            return math.nan, math.nan, True
        lower = la - math.log(a.f_max - fa)
    if b.method == "interpolated":
        if fb >= b.f_max:
            return math.nan, math.nan, True
        upper = math.log(b.f_max - fb) - lb
    if lower > upper + 2e-12:
        return math.nan, math.nan, True
    if lower > upper:    # Rounding at a single feasible boundary composition.
        lower = upper
    if math.isinf(lower):
        lower = min(-8., upper - 8.)
        while difference(lower) < 0:
            lower = -2. * abs(lower) - 8.
            if lower < -1e5:
                raise RuntimeError("Could not bracket the binary IAST solution.")
    if math.isinf(upper):
        upper = max(8., lower + 8.)
        while difference(upper) > 0:
            upper = 2. * abs(upper) + 8.
            if upper > 1e5:
                raise RuntimeError("Could not bracket the binary IAST solution.")
    dl, du = difference(lower), difference(upper)

    def root_at_bound(s, residual):
        pa, pb = pure_logs(s)
        scale = max(a._value(pa, True), b._value(pb, True))
        return abs(residual) <= 8e-13 * scale

    if root_at_bound(lower, dl):
        s = lower
    elif root_at_bound(upper, du):
        s = upper
    elif dl < 0 or du > 0:
        return math.nan, math.nan, True
    else:
        s = brentq(difference, lower, upper, xtol=3e-13, rtol=2e-14)
    pa, pb = pure_logs(s)
    qa, qb = a._value(pa), b._value(pb)
    if qa <= 0 or qb <= 0:
        raise ValueError("IAST needs positive pure uptake at the reference fugacities.")
    log_xa, log_xb = -np.logaddexp(0., -s), -np.logaddexp(0., s)
    log_total = -np.logaddexp(log_xa-math.log(qa), log_xb-math.log(qb))
    return (math.exp(log_xa+log_total), math.exp(log_xb+log_total),
            bool(a._outside(pa) or b._outside(pb)))


def predict(route, fits, partial_pressures_bar):
    """Return (q_A, q_B, extrapolated) at two ideal-gas partial pressures.

    The flag uses required pure reference fugacities for IAST and component
    fugacities for EDSL. Below the first positive measurement, an interpolated
    curve follows the line from the origin. Above the last knot, the IAST
    calculation returns (nan, nan, True). Zero-fugacity components are absent.
    """
    route = _name(route)
    if route not in ("iast", "edsl_aligned", "edsl_crossed"):
        raise ValueError(f"Unknown mixture route: {route!r}")
    a, b = fits
    if not isinstance(a, FittedPure) or not isinstance(b, FittedPure):
        raise ValueError("Supply two fitted pure-component isotherms in component order.")
    if route.startswith("edsl") and (a.method != "dsl" or b.method != "dsl"):
        raise ValueError("EDSL requires two dual-site Langmuir pure-component fits.")
    fa, fb = map(_fugacity, partial_pressures_bar)
    if fa == 0 and fb == 0:
        return 0., 0., False
    if fa == 0 or fb == 0:
        pure, f = (b, fb) if fa == 0 else (a, fa)
        lp = math.log(f)
        if pure.method == "interpolated" and f > pure.f_max:
            return math.nan, math.nan, True
        q0, outside = pure._value(lp), pure._outside(lp)
        return (0., q0, outside) if fa == 0 else (q0, 0., outside)
    if route == "iast":
        return _iast(a, b, fa, fb)
    terms_a = list(zip(a.parameters[::2], a.parameters[1::2]))
    terms_b = list(zip(b.parameters[::2], b.parameters[1::2]))
    if route == "edsl_crossed":
        terms_b.reverse()
    qa, qb = 0., 0.
    la, lb = math.log(fa), math.log(fb)
    for (ca, ba), (cb, bb) in zip(terms_a, terms_b):
        ua, ub = math.log(ba) + la, math.log(bb) + lb
        denominator = logsumexp([0., ua, ub])
        qa += ca*math.exp(ua-denominator)
        qb += cb*math.exp(ub-denominator)
    return qa, qb, bool(a._outside(la) or b._outside(lb))
