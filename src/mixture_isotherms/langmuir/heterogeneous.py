"""Binary heterogeneous-surface equilibrium models at one temperature.

AHEL: Kapoor, Ritter & Yang (1990), doi:10.1021/la00093a022. The analytical
special case shares the uniform log-affinity half-width between components.
HIAS: Valenzuela et al. (1988), doi:10.1002/aic.690340306, Eqs. 6–13 and
Appendix. Our pure-component fits fix the binomial skew parameter at the tabulated 0.30,
profile the truncation index, and minimise absolute-loading squared residuals.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import binom


IDS = {"AHEL_uniform", "HIAS_binomial"}


def _inputs(pure, minimum):
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    checked = []
    for f, q in pure:
        f, q = np.asarray(f, dtype=float), np.asarray(q, dtype=float)
        if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all()
                or not np.isfinite(q).all() or (f < 0).any() or (q < 0).any()
                or np.any(q[f == 0] != 0)):
            raise ValueError("Supply paired finite, nonnegative pure-component data with zero uptake at zero fugacity.")
        positive = f > 0
        if np.unique(f[positive]).size < minimum or not np.any(q[positive] > 0):
            raise ValueError(f"Supply at least {minimum} distinct positive pure-component fugacities and positive uptake.")
        checked.append((f[positive], q[positive]))
    return checked


def _states(f):
    f = np.asarray(f, dtype=float)
    if f.ndim != 2 or f.shape[1] != 2 or (f < 0).any() or not np.isfinite(f).all():
        raise ValueError("Supply two finite, nonnegative component fugacities per state (bar).")
    return f


def _outside(f, bounds):
    return (f > 0) & ((f < bounds[:, 0] * (1-1e-10)) | (f > bounds[:, 1] * (1+1e-10)))


def _pure_bounds(curves):
    return np.array([(f.min(), f.max()) for f, q in curves])


def hel_patch_average(f, capacities, affinities, weights):
    """Local extended Langmuir, summed over known joint energy patches.

    capacities: two species-specific capacities (mol/kg). affinities: (patch,gas)
    in bar^-1. Dimensionless nonnegative joint-patch weights must sum to one.
    A uniform-energy HEL integral can be represented with quadrature nodes;
    this function does not infer the energy distributions from two unary curves.
    """
    f = _states(f)
    cap = np.asarray(capacities, dtype=float)
    b = np.asarray(affinities, dtype=float)
    w = np.asarray(weights, dtype=float)
    if (cap.shape != (2,) or (cap <= 0).any() or not np.isfinite(cap).all()
            or b.ndim != 2 or b.shape[1] != 2 or (b <= 0).any() or not np.isfinite(b).all()
            or w.shape != (len(b),) or (w < 0).any() or not np.isfinite(w).all()
            or not np.isclose(w.sum(), 1, rtol=0, atol=1e-10)):
        raise ValueError("Invalid species capacities, joint affinities, or normalized patch weights.")
    activity = f[:, None, :] * b
    local = cap * activity / (1 + activity.sum(axis=2, keepdims=True))
    return np.einsum("nki,k->ni", local, w)


def _uniform_occupancy(activity, width):
    """Mean logistic occupancy for a uniform log-affinity half-width."""
    if width < 1e-5:
        return activity / (1 + activity)
    return (np.log1p(activity*np.exp(width)) - np.log1p(activity*np.exp(-width))) / (2*width)


class _Predictor:
    def __call__(self, f):
        q, outside = self.states(np.asarray(f, dtype=float)[None, :])
        return float(q[0, 0]), float(q[0, 1]), bool(outside[0])


@dataclass
class AHEL(_Predictor):
    capacities: np.ndarray
    affinities: np.ndarray
    width: float
    bounds: np.ndarray

    def states(self, f):
        f = _states(f)
        a = f * self.affinities
        total = a.sum(axis=1)
        fractions = np.divide(a, total[:, None], out=np.zeros_like(a), where=total[:, None] > 0)
        q = self.capacities * fractions * _uniform_occupancy(total, self.width)[:, None]
        return q, _outside(f, self.bounds).any(axis=1)


def fit_ahel(pure):
    curves = _inputs(pure, minimum=3)
    maxima = np.array([q.max() for f, q in curves])
    fscale = np.array([np.exp(np.mean(np.log(f))) for f, q in curves])

    def residual(a):
        cap, b = maxima * np.exp(a[:2]), np.exp(a[2:4]) / fscale
        return np.concatenate([c * _uniform_occupancy(k * f, a[4]) - q
                               for (f, q), c, k in zip(curves, cap, b)]) / maxima.max()

    runs = [least_squares(residual, [0.2, 0.2, 0., 0., w],
                          bounds=([-12., -12., -35., -35., 0], [18., 18., 35., 35., 30.]),
                          ftol=1e-11, xtol=1e-11, gtol=1e-11) for w in (.3, 2, 7)]
    good = [r for r in runs if r.success and np.isfinite(r.cost)]
    if not good:
        raise ValueError("The shared-width AHEL pure-component fit did not converge.")
    v = min(good, key=lambda r: r.cost).x
    return AHEL(maxima*np.exp(v[:2]), np.exp(v[2:4])/fscale, v[4], _pure_bounds(curves))


@lru_cache(maxsize=128)
def _binomial(cutoff, skew):
    if int(cutoff) != cutoff or not 0 <= cutoff <= 40 or not 0 < skew < 1:
        raise ValueError("The 40-trial binomial needs 0 ≤ cutoff ≤ 40 and 0 < skew < 1.")
    j = np.arange(cutoff + 1, dtype=float)
    w = binom.pmf(j, 40, skew)
    return j, w / w.sum()


@dataclass(frozen=True)
class BinomialPure:
    capacity: float
    log_b0: float  # j=0, expressed relative to 1 bar
    energy_step_RT: float
    cutoff: int
    skew: float = .30

    def sites(self):
        j, w = _binomial(self.cutoff, self.skew)
        if (not np.isfinite([self.capacity, self.log_b0, self.energy_step_RT]).all()
                or self.capacity <= 0 or self.energy_step_RT < 0):
            raise ValueError("Invalid binomial pure-component isotherm parameters.")
        return self.log_b0 + j*self.energy_step_RT, w

    def loading(self, f):
        b, w = self.sites()
        f = np.asarray(f, dtype=float)
        if (f < 0).any() or not np.isfinite(f).all():
            raise ValueError("Fugacity must be finite and nonnegative.")
        with np.errstate(divide="ignore"):
            return self.capacity * (expit(np.log(f)[..., None] + b) @ w)


def fit_binomial(f, q):
    """Single-temperature pure-component fit using k=40, u=0.30 and k*=1,…,40."""
    qscale = q.max()
    log_f = np.log(f)
    mid = np.mean(log_f)
    log_f = (log_f - mid)[:, None]
    target = q / qscale
    best = None
    for cutoff in range(40, 0, -1):
        j, w = _binomial(cutoff, .30)
        centered = j - j @ w

        def value_jac(v):
            cap = np.exp(v[0])
            occ = expit(log_f + v[1] + v[2]*centered)
            deriv = cap * occ * (1-occ)
            pred = cap * (occ @ w)
            jac = np.column_stack([pred, deriv @ w, deriv @ (w*centered)])
            return pred-target, jac

        for step in (.3, 2.5):
            result = least_squares(lambda v: value_jac(v)[0], [.15, 0., step],
                                   jac=lambda v: value_jac(v)[1],
                                   bounds=([-12., -35., 0], [18., 35., 12.]),
                                   ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=180)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best[0]):
                cap, log_b, gap = result.x
                best = (result.cost, BinomialPure(qscale*np.exp(cap), log_b-mid-gap*(j@w),
                                                   gap, cutoff))
        if best is not None and best[0] < 1e-20:
            break
    if best is None:
        raise ValueError("The truncated-binomial pure-component fit did not converge.")
    return best[1]


class HIAS(_Predictor):
    def __init__(self, pure, bounds):
        self.pure = tuple(pure)
        if len(self.pure) != 2:
            raise ValueError("HIAS needs two binomial pure-component fits.")
        self.cap = np.array([p.capacity for p in pure])
        self.bounds = np.asarray(bounds, dtype=float)
        sites = [p.sites() for p in pure]
        # The sorted union of both cumulative distributions gives the exact
        # discrete integral for perfect positive energy correlation (Fig. 5).
        cdf = [np.minimum(1., np.cumsum(w)) for b, w in sites]
        for ends in cdf:
            ends[-1] = 1.
        edges = np.unique(np.r_[0., cdf[0], cdf[1]])
        self.weights = np.diff(edges)
        self.log_b = np.column_stack([b[np.searchsorted(c, edges[1:], side="left")]
                                      for (b, w), c in zip(sites, cdf)])

    def states(self, f):
        f = _states(f)
        q = np.zeros_like(f)
        outside = np.zeros(len(f), dtype=bool)
        for i, pure in enumerate(self.pure):
            rows = (f[:, i] > 0) & (f[:, 1-i] == 0)
            q[rows, i] = pure.loading(f[rows, i])
            outside[rows] = _outside(f[rows], self.bounds).any(axis=1)
        mixed = (f > 0).all(axis=1)
        # Bound peak memory when scoring a full operating grid.
        indices = np.flatnonzero(mixed)
        for start in range(0, len(indices), 256):
            chunk = indices[start:start+256]
            q[chunk], outside[chunk] = self._mixed(f[chunk])
        return q, outside

    def _mixed(self, f):
        log_a = np.log(f)[:, None, :] + self.log_b
        pure_psi = self.cap * np.logaddexp(0., log_a)
        lo, hi = pure_psi.max(axis=2), pure_psi.sum(axis=2)
        # Invert local Langmuir spreading pressure, then solve sum_i f_i/f_i0 = 1.
        # The highest unary spreading pressure and their sum bracket every root.
        def state_at(psi):
            reduced = psi[:, :, None] / self.cap
            log_bf0 = reduced + np.log(-np.expm1(-reduced))
            x = np.exp(np.minimum(log_a - log_bf0, 1.))
            return x, reduced, log_bf0

        for _ in range(48):
            mid = .5*(lo+hi)
            above = state_at(mid)[0].sum(axis=2) > 1.
            lo, hi = np.where(above, mid, lo), np.where(above, hi, mid)
        x, reduced, log_bf0 = state_at(.5*(lo+hi))
        x /= x.sum(axis=2, keepdims=True)
        unary_q = self.cap * -np.expm1(-reduced)
        patch_q = x / (x / unary_q).sum(axis=2, keepdims=True)
        q = np.einsum("nki,k->ni", patch_q, self.weights)
        lo, hi = np.log(self.bounds).T
        log_f0 = log_bf0 - self.log_b
        outside = ((log_f0 < lo-1e-10) | (log_f0 > hi+1e-10)).any(axis=(1, 2))
        return q, outside


def train(workflow, pure, calibration=None):
    if workflow == "AHEL_uniform":
        return fit_ahel(pure)
    if workflow == "HIAS_binomial":
        curves = _inputs(pure, minimum=4)
        return HIAS(tuple(fit_binomial(f, q) for f, q in curves), _pure_bounds(curves))
    raise ValueError(f"Unknown heterogeneous adsorption model {workflow!r}.")
