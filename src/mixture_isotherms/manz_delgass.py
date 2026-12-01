"""IAST with the Manz–Delgass (MD) general-purpose pure isotherm.

Source of the pure isotherm: T. A. Manz and W. N. Delgass, ACS Omega 11, 22171-22197 (2026),
DOI 10.1021/acsomega.5c13463 (CC BY 4.0). The paper treats one adsorbing species and gives no mixture
equation. The mixture rule is IAST (Myers and Prausnitz, DOI 10.1002/aic.690110125).

One site group g has five parameters: alpha, K1, K2, m and N. With s = (K1 x)^alpha and y = K2 x,
eqs 11 and 20 of the paper give

    Q_g = N s [B(y) + m y^m (CT - 1)] / (1 + s [G(y) + m/(m + 1) y^m (CT - 1)]),
    G(y) = (1 - y^(m+1)) / (1 - y),
    B(y) = (1 - (m + 2) y^(m+1) + (m + 1) y^(m+2)) / (1 - y)^2,
    CT = (1 + y + y^2 + y^3 + y^4)^(3/2).

At y = 1, G = m + 1 and B = (m + 1)(m + 2)/2 (eqs 21 and 22). The isotherm is the sum over the site
groups (eq 42). IAST_MD uses one site group and IAST_MD2 uses two.

Convention for x: x is the fugacity in bar, and K1 and K2 are in 1/bar. Section 2.1 of the paper allows
x = P for a gas that has no saturation pressure. For a vapour, K1 and K2 then include the factor 1/P_sat.
The scale of x does not change the parameters of the best fit other than K1 and K2, because the fitscore
does not depend on it.

Numerical form: the code writes G and B with eps = ln(K2 x). For eps > 0 it uses t = 1/y, with
G(y) = y^m G(t), and it keeps the factor y^m and the large condensation term as logarithms. This prevents
overflow for large m and large K2 x. Near eps = 0 a Taylor series in eps replaces the difference of
close terms. The loading is zero at x = 0 (section 2.7). The slope d(loading)/d(ln f) is analytic.
The integral of the loading over ln f (the reduced spreading pressure psi) uses the Sips form of eq 70
below K2 x = 1e-17 and Gauss-Legendre panels above it.

Fit (section 2.4): the parameters maximize the fitscore of eqs 43 to 49. This is the minimum of
Gamma, the integral of (sqrt(Q_exp) - sqrt(Q_model))^2 over x^(1/3) by the trapezoid rule. The bounds
of eqs 50 and 66 to 68 are made finite for the solver. With x_max the largest fugacity and q_max the
largest loading of the data:

    0.05 <= alpha <= 10,
    1e-8 <= K1 x_max <= 1e8 and 1e-8 <= K2 x_max <= 1e8,
    1e-4 <= N / q_max <= 1e4,
    0 <= m <= 50 (the paper also allows m = infinity; the fit does not).

The fit uses a fixed set of starts, so it is reproducible. With two site groups, group 1 has the larger
K1. Every parameter set in these bounds gives a monotone isotherm with zero loading at x = 0, also when
the data cannot identify a parameter.
"""
import math
from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit

from ._solution import IASTModel

IDS = {"IAST_MD", "IAST_MD2"}
SITE_GROUPS = {"IAST_MD": 1, "IAST_MD2": 2}

ALPHA_BOUNDS = (0.05, 10.)
K_SPAN = 1e8
N_BOUNDS = (1e-4, 1e4)
M_MAX = 50.

# Below this |ln(K2 x)| the geometric sums use their Taylor series in ln(K2 x).
SERIES_BELOW = 0.1
SERIES_TERMS = 48
# Below K2 x = TAIL_Y a site group is the Sips isotherm of eq 70 to a relative difference below 1e-15.
TAIL_Y = 1e-17
# Gauss-Legendre panels for psi. The panel width is PANEL_SCALE / (alpha + m + 6), at most 1.
GAUSS_X, GAUSS_W = np.polynomial.legendre.leggauss(20)
PANEL_SCALE = 2. * math.pi
# A site group is saturated when its loading is within this fraction of (1 + m) N.
SATURATED = 1e-14
LOG_1_5 = math.log(1.5)


def _bernoulli_series(n):
    """Taylor coefficients of e / (exp(e) - 1), that is B_j / j!."""
    inverse = np.empty(n)
    inverse[0] = 1.
    for k in range(1, n):
        inverse[k] = inverse[k - 1] / (k + 1)
    b = np.zeros(n)
    b[0] = 1.
    for j in range(1, n):
        b[j] = -float(np.dot(b[:j][::-1], inverse[1:j + 1]))
    return b


_ORDER = np.arange(SERIES_TERMS, dtype=float)
# Taylor coefficients of e / (1 - exp(-e)).
_BERNOULLI_REFLECTED = _bernoulli_series(SERIES_TERMS) * (-1.) ** _ORDER


def _series_coefficients(m):
    """Taylor coefficients in e of H = G - 1 = expm1(m e) / (1 - exp(-e)) and of its first two derivatives.

    The coefficients are in the order of np.polyval (highest first). Each one is proportional to m.
    """
    growth = np.empty(SERIES_TERMS)
    growth[0] = m
    growth[1:] = m / np.arange(2., SERIES_TERMS + 1.)
    c = np.convolve(np.cumprod(growth), _BERNOULLI_REFLECTED)[:SERIES_TERMS]
    d1 = c[1:] * _ORDER[1:]
    d2 = d1[1:] * _ORDER[1:-1]
    return c[::-1], d1[::-1], d2[::-1]


def _geometric(e, m, coefficients):
    """G(e) = (exp((m + 1) e) - 1) / (exp(e) - 1) and its first two derivatives in e, for e <= 0.

    G = 1 + H with H = -expm1(m e) / expm1(-e). This form keeps the relative accuracy for small m.
    """
    with np.errstate(all="ignore"):
        a, r = np.expm1(m * e), 1. / np.expm1(-e)
        first = m * (1. + a) + a * (1. + r)
        h = -a * r
        h1 = -r * first
        h2 = -r * (m * m * (1. + a) - a * (1. + r)) - 2. * r * (1. + r) * first
    near = e > -SERIES_BELOW
    if near.any():
        en = e[near]
        c, c1, c2 = coefficients
        h[near], h1[near], h2[near] = np.polyval(c, en), np.polyval(c1, en), np.polyval(c2, en)
    return 1. + h, h1, h2


def _site_group(u, alpha, ln_k1, ln_k2, m, coefficients=None):
    """Fractional loading F = Q_g / N_g of one site group at u = ln x (finite array).

    Returns F, 1 - theta and r, where dF/du = F (alpha (1 - theta) + r) and r = dF/d(ln K2) / F.
    theta is the fraction of the regions that hold at least one molecule.
    """
    ln_s = alpha * (ln_k1 + u)
    if m == 0. or ln_k2 == -math.inf:
        return expit(ln_s), expit(-ln_s), np.zeros_like(u)
    a = m + 1.
    if coefficients is None:
        coefficients = _series_coefficients(m)
    eps = ln_k2 + u
    upper = eps > 0.
    e = -np.abs(eps)                                   # ln y below y = 1, ln(1/y) above
    g0, g1, g2 = _geometric(e, m, coefficients)
    # Values divided by y^m above y = 1: G(y) = y^m G(1/y).
    h1 = np.where(upper, m * g0 - g1, g1)               # dG/de
    rising = np.where(upper, g1, m * g0 - g1)           # m G - dG/de
    curvature = np.where(upper, g2, m * (m * g0 - 2. * g1) + g2)   # m^2 G - 2m dG/de + d2G/de2
    spread = g0 * g2 - g1 * g1                          # G G'' - G'^2, the same on both sides
    y = np.exp(e)
    poly = y * (1. + y * (1. + y * (1. + y)))
    ln_ct = 1.5 * np.log1p(poly) + np.where(upper, 6. * eps, 0.)     # ln CT (eq 11)
    with np.errstate(divide="ignore"):
        ln_c1 = ln_ct + np.log(-np.expm1(-ln_ct))                     # ln(CT - 1)
        ln_rate = (np.where(upper, np.log(4. + y * (3. + y * (2. + y))), e + np.log(1. + y * (2. + y * (3. + 4. * y))))
                   + LOG_1_5 - np.log1p(poly))                       # ln(d ln CT / d eps)
    shift = np.where(upper, 0., m * e)
    ln_w = shift + ln_c1                                # ln(y^m (CT - 1)), divided by y^m above y = 1
    ln_scale = np.maximum(ln_w, 0.)
    inv = np.exp(-ln_scale)
    w = np.exp(ln_w - ln_scale)
    w_rate = np.exp(shift + ln_ct + ln_rate - ln_scale)   # y^m dCT/de, same scale
    ratio = m / a
    p = (g0 + h1) * inv + m * w                         # numerator bracket of eq 20 (B + m y^m (CT - 1))
    r = g0 * inv + ratio * w                            # denominator bracket of eq 20
    r_rate = h1 * inv + ratio * (m * w + w_rate)
    # d ln(P/R)/d eps without the difference of close terms.
    cross = inv * inv * spread + ratio * inv * (w * curvature + w_rate * rising)
    z = ln_s + np.where(upper, m * eps, 0.) + np.log(r) + ln_scale
    theta, rest = expit(z), expit(-z)
    return p / r * theta, rest, cross / (p * r) + rest * r_rate / r


class SiteGroup:
    """One MD site group (eq 20): alpha > 0, K1 > 0 and K2 >= 0 in 1/bar, finite m >= 0, N > 0 in mol/kg."""

    def __init__(self, alpha, k1, k2, m, capacity):
        values = tuple(float(v) for v in (alpha, k1, k2, m, capacity))
        if (not all(math.isfinite(v) for v in values) or values[0] <= 0 or values[1] <= 0 or values[2] < 0
                or values[3] < 0 or values[4] <= 0):
            raise ValueError("An MD site group requires finite alpha > 0, K1 > 0, K2 >= 0, m >= 0 and N > 0.")
        self.alpha, self.k1, self.k2, self.m, self.capacity = values
        self.ln_k1 = math.log(self.k1)
        self.ln_k2 = math.log(self.k2) if self.k2 > 0 else -math.inf
        self.sips = self.m == 0. or self.k2 == 0.
        self._coefficients = None if self.sips else _series_coefficients(self.m)
        # Anchors of psi: psi(u_tail + k h) for k = 0 .. len - 1.
        if not self.sips:
            self.u_tail = math.log(TAIL_Y) - self.ln_k2
            self.width = min(1., PANEL_SCALE / (self.alpha + self.m + 6.))
            self._anchors = np.array([self._sips_psi(self.u_tail)])
            self._saturated = None

    def parameters(self):
        return self.alpha, self.k1, self.k2, self.m, self.capacity

    def values(self, u):
        """Loading (mol/kg) and its derivative in ln f at u = ln f (finite array)."""
        f, rest, rate = _site_group(u, self.alpha, self.ln_k1, self.ln_k2, self.m, self._coefficients)
        q = self.capacity * f
        return q, q * (self.alpha * rest + rate)

    def _sips_psi(self, u):
        return self.capacity / self.alpha * float(np.logaddexp(0., self.alpha * (self.ln_k1 + u)))

    def _panels(self, start, count):
        """Gauss-Legendre integrals of the loading over panels start .. start + count - 1."""
        h = self.width
        left = self.u_tail + h * np.arange(start, start + count)
        nodes = (left[:, None] + .5 * h * (GAUSS_X + 1.)).ravel()
        q = self.values(nodes)[0].reshape(count, -1)
        return .5 * h * (q @ GAUSS_W), q[-1, -1]

    def _extend(self, index):
        """Add anchors up to index or up to saturation."""
        while self._saturated is None and len(self._anchors) <= index:
            count = min(max(64, len(self._anchors)), 4096)
            integrals, last = self._panels(len(self._anchors) - 1, count)
            self._anchors = np.concatenate([self._anchors, self._anchors[-1] + np.cumsum(integrals)])
            if last >= (1. - SATURATED) * (1. + self.m) * self.capacity:
                self._saturated = len(self._anchors) - 1

    def psi(self, u):
        """Integral of the loading over ln f from zero fugacity to u = ln f (scalar)."""
        if u == -math.inf:
            return 0.
        if self.sips or u <= self.u_tail:
            return self._sips_psi(u)
        h = self.width
        index = int((u - self.u_tail) // h)
        self._extend(index)
        if self._saturated is not None and index >= self._saturated:
            k = self._saturated
            return float(self._anchors[k] + (1. + self.m) * self.capacity * (u - (self.u_tail + k * h)))
        left = self.u_tail + index * h
        span = u - left
        q = self.values(left + .5 * span * (GAUSS_X + 1.))[0]
        return float(self._anchors[index] + .5 * span * (q @ GAUSS_W))


class ManzDelgass:
    """The MD isotherm: the sum of site groups (eq 42). x is the fugacity in bar; loadings in mol/kg."""

    def __init__(self, groups):
        self.groups = tuple(g if isinstance(g, SiteGroup) else SiteGroup(*g) for g in groups)
        if not self.groups:
            raise ValueError("The MD isotherm requires at least one site group.")

    def parameters(self):
        """Rows (alpha, K1 1/bar, K2 1/bar, m, N mol/kg), one for each site group."""
        return [g.parameters() for g in self.groups]

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        u = np.array([logf])
        q = slope = psi = 0.
        for group in self.groups:
            value, rate = group.values(u)
            q += float(value[0])
            slope += float(rate[0])
            psi += group.psi(logf)
        return q, slope, psi

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        flat = f.ravel()
        q = np.zeros(flat.shape)
        positive = flat > 0
        if positive.any():
            u = np.log(flat[positive])
            q[positive] = sum(group.values(u)[0] for group in self.groups)
        q = q.reshape(f.shape)
        return float(q) if q.ndim == 0 else q

    def slope(self, fugacity):
        """d(loading)/d(ln f) at positive fugacities."""
        u = np.log(np.asarray(fugacity, dtype=float))
        return sum(group.values(np.atleast_1d(u))[1] for group in self.groups)

    def spreading_pressure(self, fugacity):
        """Reduced spreading pressure psi (mol/kg): the integral of loading over ln f from zero fugacity."""
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def _trapezoid_weights(cube_roots):
    """Weights of eqs 54 to 56 for sorted values of x^(1/3)."""
    w = np.zeros(len(cube_roots))
    if len(cube_roots) > 1:
        d = np.diff(cube_roots)
        w[:-1] += .5 * d
        w[1:] += .5 * d
    return w


def fitscore(fugacity, measured, model):
    """Fitscore of eqs 43 to 49 with Gamma and Lambda by the trapezoid rule over x^(1/3).

    Returns (fitscore, Gamma, Lambda). The points are sorted by fugacity first.
    """
    x, qe, qm = (np.asarray(v, dtype=float) for v in (fugacity, measured, model))
    if x.ndim != 1 or x.shape != qe.shape or x.shape != qm.shape or len(x) < 2:
        raise ValueError("Supply at least two paired points.")
    if not (np.isfinite(x).all() and np.isfinite(qe).all() and np.isfinite(qm).all()) or (x < 0).any() \
            or (qe < 0).any() or (qm < 0).any():
        raise ValueError("Fugacities and loadings must be finite and nonnegative (eq 46).")
    order = np.argsort(x, kind="stable")
    w = _trapezoid_weights(np.cbrt(x[order]))
    gamma = float(w @ (np.sqrt(qe[order]) - np.sqrt(qm[order])) ** 2)
    lam = float(w @ qe[order])
    if lam == 0 and gamma == 0:
        return 1., gamma, lam
    return math.sqrt(lam) / (math.sqrt(lam) + math.sqrt(gamma)), gamma, lam


def _bounds(groups):
    low = [ALPHA_BOUNDS[0], -math.log(K_SPAN), -math.log(K_SPAN), 0., math.log(N_BOUNDS[0])]
    high = [ALPHA_BOUNDS[1], math.log(K_SPAN), math.log(K_SPAN), M_MAX, math.log(N_BOUNDS[1])]
    return np.array(low * groups), np.array(high * groups)


class _Objective:
    """Weighted residuals sqrt(w) (sqrt(q_exp) - sqrt(q_model)) in scaled units (eq 51).

    The Jacobian is analytic except for m, which uses a one-sided difference. The values of the site
    groups at the last residual are kept for the Jacobian at the same parameters.
    """

    def __init__(self, u, target, weights):
        self.u, self.root_target, self.root_weight = u, np.sqrt(target), np.sqrt(weights)
        self._last = None

    def _groups(self, v):
        key = np.asarray(v, dtype=float).tobytes()
        if self._last is None or self._last[0] != key:
            values = [_site_group(self.u, *v[5 * g:5 * g + 4]) for g in range(len(v) // 5)]
            self._last = key, values
        return self._last[1]

    def residual(self, v):
        total = sum(math.exp(v[5 * g + 4]) * values[0] for g, values in enumerate(self._groups(v)))
        return self.root_weight * (self.root_target - np.sqrt(total))

    def jacobian(self, v):
        columns = []
        total = 0.
        for g, (f, rest, rate) in enumerate(self._groups(v)):
            alpha, l1, l2, m, ln_n = v[5 * g:5 * g + 5]
            capacity = math.exp(ln_n)
            q = capacity * f
            total = total + q
            step = 1e-7 * (1. + m) * (1. if m < M_MAX else -1.)
            dm = capacity * (_site_group(self.u, alpha, l1, l2, m + step)[0] - f) / step
            columns += [q * rest * (l1 + self.u), q * rest * alpha, q * rate, dm, q]
        scale = -self.root_weight / (2. * np.sqrt(np.maximum(total, 1e-300)))
        return np.column_stack(columns) * scale[:, None]


def _solve(objective, start, low, high, max_nfev):
    start = np.clip(np.asarray(start, dtype=float), low, high)
    try:
        result = least_squares(objective.residual, start, jac=objective.jacobian, bounds=(low, high),
                               x_scale="jac", ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=max_nfev)
    except (ValueError, FloatingPointError):
        return None
    if not np.isfinite(result.cost):
        return None
    return result.x, float(2. * result.cost)


def _best(objective, starts, low, high, keep=4, screen=60, refine=800):
    """Short runs from all starts, then full runs from the best distinct few. Ties keep the earlier start."""
    trial = []
    for start in starts:
        found = _solve(objective, start, low, high, screen)
        if found is not None:
            trial.append(found)
    if not trial:
        raise RuntimeError("The MD fit did not converge from any start.")
    trial.sort(key=lambda item: item[1])
    chosen = []
    for x, gamma in trial:
        if all(abs(gamma - other) > 1e-7 * max(gamma, other) for _, other in chosen):
            chosen.append((x, gamma))
        if len(chosen) == keep:
            break
    best = None
    for x, _ in chosen:
        found = _solve(objective, x, low, high, refine)
        if found is not None and (best is None or found[1] < best[1]):
            best = found
    if best is None:
        raise RuntimeError("The MD fit did not converge.")
    return best


def _one_group_starts(u, low_l, high_l):
    q25, q50, q75 = np.quantile(u, [.25, .5, .75])
    sips = [[alpha, -position, low_l, 0., math.log(1.2)]
            for alpha in (.6, 1., 1.6) for position in (q25, q50, q75)]
    yield from sips
    for position in (-q75, -q25):
        for l2 in (-q50, 0., 2.):
            for m in (.5, 3.):
                yield [1., position, l2, m, math.log(1. / (1. + m))]
    yield [1., -q50, high_l - 1., 1., math.log(.5)]


def _two_group_starts(v, u, low_l2):
    """Starts from the one-group optimum (an empty second group, an added Sips group, a split) and two steps."""
    alpha, l1, l2, m, ln_n = v
    yield np.r_[v, [1., l1, low_l2, 0., math.log(N_BOUNDS[0])]]
    positions = np.quantile(u, [.1, .3, .5, .7, .9])
    for position in positions:
        yield np.r_[[alpha, l1, l2, m, ln_n + math.log(.7)], [1., -position, low_l2, 0., ln_n + math.log(.3)]]
    yield np.r_[[alpha, l1 + 1.5, l2, m, ln_n + math.log(.5)], [alpha, l1 - 1.5, l2, m, ln_n + math.log(.5)]]
    for i, first in enumerate(positions):
        for second in positions[i + 1:]:
            yield np.r_[[1., -first, -first, 2., ln_n + math.log(.15)], [1., -second, -second, 2., ln_n + math.log(.15)]]


def _order(v, groups):
    rows = sorted((tuple(v[5 * g:5 * g + 5]) for g in range(groups)), key=lambda r: (-r[1], -r[4], -r[0]))
    return np.array([value for row in rows for value in row])


def _objective(f, q):
    """The objective of eq 51 for data sorted by fugacity, with x / x_max and q / q_max."""
    x_max, q_max = float(f.max()), float(q.max())
    weights = _trapezoid_weights(np.cbrt(f / x_max))
    positive = f > 0
    return _Objective(np.log(f[positive] / x_max), q[positive] / q_max, weights[positive]), x_max, q_max


@lru_cache(maxsize=32)
def _fit_scaled(f, q, groups):
    """Best scaled parameters for sorted data (tuples). The two-group fit starts from the one-group fit."""
    objective = _objective(np.array(f), np.array(q))[0]
    if groups == 1:
        low, high = _bounds(1)
        v = _best(objective, _one_group_starts(objective.u, low[2], high[2]), low, high)[0]
    else:
        low, high = _bounds(2)
        v = _best(objective, _two_group_starts(np.array(_fit_scaled(f, q, 1)), objective.u, low[2]), low, high)[0]
        v = _order(v, 2)
    return tuple(float(value) for value in v)


def fit_manz_delgass(fugacity, loading, groups=1):
    """Fit the MD isotherm with one or two site groups to one pure isotherm (fitscore objective, eqs 43 to 50)."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    if groups not in (1, 2):
        raise ValueError("The MD fit uses one or two site groups.")
    needed = 5 * groups
    if len(np.unique(f[f > 0])) < needed or q.max() <= 0:
        raise ValueError(f"{needed} distinct positive fugacities and positive adsorption are required.")
    order = np.argsort(f, kind="stable")
    f, q = f[order], q[order]
    v = _fit_scaled(tuple(f), tuple(q), groups)
    x_max, q_max = float(f.max()), float(q.max())
    return ManzDelgass([(v[5 * g], math.exp(v[5 * g + 1]) / x_max, math.exp(v[5 * g + 2]) / x_max, v[5 * g + 3],
                         math.exp(v[5 * g + 4]) * q_max) for g in range(groups)])


def train(workflow, pure, calibration=None):
    """Train IAST with MD pure fits. The flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Manz–Delgass workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure isotherms are required.")
    model = IASTModel([fit_manz_delgass(f, q, SITE_GROUPS[workflow]) for f, q in pure])
    bounds = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        bounds.append((f[f > 0].min(), f.max()))

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                      for v, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
