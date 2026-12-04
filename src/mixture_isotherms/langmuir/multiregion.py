"""Multiregion Langmuir isotherms at one temperature."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from ..core._cohort_equations import multisite_pure
from ..core._cohort_fit import data_key
from ..core.models import fit_pure


def mrel(fugacities, capacities, affinities):
    """Return absolute component loadings (mol/kg) for fugacities in bar.

    Inputs may describe one or several states. The last fugacity axis lists
    components in the order of the two parameter vectors. Each gas has one
    pure Langmuir capacity (mol/kg) and affinity (1/bar).
    """
    f = np.asarray(fugacities, dtype=float)
    qsat = np.asarray(capacities, dtype=float)
    b = np.asarray(affinities, dtype=float)
    if (qsat.ndim != 1 or qsat.size == 0 or b.shape != qsat.shape or
            np.any(~np.isfinite(qsat)) or np.any(qsat <= 0) or
            np.any(~np.isfinite(b)) or np.any(b <= 0)):
        raise ValueError("Supply one positive, finite capacity and affinity for each gas.")
    if f.ndim == 0 or f.shape[-1] != len(b) or np.any(~np.isfinite(f)) or np.any(f < 0):
        raise ValueError("Supply finite, nonnegative component fugacities in bar.")

    with np.errstate(divide="ignore"):
        log_bf = np.log(b) + np.log(f)
    loadings = np.zeros_like(f)
    previous = 0.
    for ceiling in np.unique(qsat):
        # Only gases whose pure capacity reaches this region compete for it.
        accessible = qsat >= ceiling
        log_u = log_bf[..., accessible]
        log_denominator = np.logaddexp.reduce(log_u, axis=-1, keepdims=True, initial=0.)
        loadings[..., accessible] += (ceiling - previous) * np.exp(log_u - log_denominator)
        previous = ceiling
    return loadings


def mr_msl(fugacities, capacities, affinities, footprints):
    """Bai et al. (2003), Eqs. 1–8; input K follows theta/(1-theta)**n=K*f."""
    f = np.asarray(fugacities, dtype=float)
    cap, affinity, n = [np.asarray(values, dtype=float)
                        for values in (capacities, affinities, footprints)]
    if (cap.ndim != 1 or cap.size == 0 or affinity.shape != cap.shape or n.shape != cap.shape or
            any(not np.isfinite(v).all() for v in (cap, affinity, n)) or
            (cap <= 0).any() or (affinity <= 0).any() or (n < 1.).any()):
        raise ValueError("Supply positive finite capacities, affinities and site counts of at least one.")
    if f.ndim == 0 or f.shape[-1] != cap.size or not np.isfinite(f).all() or (f < 0).any():
        raise ValueError("Supply finite nonnegative component fugacities in bar.")
    inventory = cap * n
    if not np.isfinite(inventory).all():
        raise ValueError("Site inventories must be finite.")
    with np.errstate(divide="ignore"):
        log_u = np.log(f) + np.log(affinity)
    uptake = np.zeros_like(f)
    previous = 0.
    for ceiling in np.unique(inventory):
        permitted = inventory >= ceiling
        log_activities = log_u[..., permitted]
        sizes = n[permitted]
        # t = -log(vacant fraction). exp(-t) + sum(K*f*exp(-n*t)) falls
        # monotonically from 1 + sum(K*f) to 0. Since n >= 1, log(1+sum(K*f))
        # is an upper bound for the root.
        hi = np.logaddexp.reduce(log_activities, axis=-1, initial=0., keepdims=True)
        lo = np.zeros_like(hi)
        for _ in range(54):
            t = (lo + hi) / 2
            balance = np.logaddexp.reduce(log_activities - sizes*t, axis=-1, keepdims=True)
            below_root = np.logaddexp(-t, balance) > 0
            lo, hi = np.where(below_root, t, lo), np.where(below_root, hi, t)
        theta = np.exp(log_activities - sizes*((lo+hi)/2))
        uptake[..., permitted] += (ceiling - previous)/sizes * theta
        previous = ceiling
    return uptake


def fit_multisite_pure(f, q):
    """Independent pure-component fit of (molecular capacity, K, number of sites occupied)."""
    f, q = np.asarray(f, dtype=float), np.asarray(q, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or
            not np.isfinite(q).all() or (f < 0).any() or (q < 0).any() or (q[f == 0] != 0).any()):
        raise ValueError("Pure component data must give finite nonnegative paired values.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 3 or not (q > 0).any():
        raise ValueError("A multisite pure-component fit requires three distinct positive fugacities and uptake.")
    cap_start, affinity_start = fit_pure("langmuir", f, q).parameters
    norm = np.linalg.norm(q)
    lo, hi = np.log([1.e-12, 1.e-12, 1.]), np.log([1.e6, 1.e10, 20.])
    best = None
    for size in (1., 3., 8.):
        start = np.clip(np.log([cap_start*size**0.5, affinity_start/size**0.5, size]), lo, hi)

        def values(z):
            cap, k, n = np.exp(z)
            theta = multisite_pure(f, n, n, k/n)
            return cap, n, theta

        def residual(z):
            cap, _, theta = values(z)
            return (cap*theta-q)/norm

        def jac(z):
            cap, n, theta = values(z)
            vacancy = np.maximum(1-theta, 1e-300)
            sensitivity = theta*vacancy/(vacancy+n*theta)
            return cap/norm * np.column_stack((theta, sensitivity, sensitivity*n*np.log(vacancy)))

        result = least_squares(residual, start, jac=jac, bounds=(lo, hi), max_nfev=550,
                               ftol=1e-11, xtol=1e-11, gtol=1e-11)
        if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
            best = result
        if best is not None and best.cost < 1e-24:
            break
    if best is None:
        raise ValueError("Independent multisite Langmuir pure-component fit did not converge.")
    return np.exp(best.x)


@dataclass(frozen=True)
class MultiregionMSL:
    parameters: np.ndarray
    windows: np.ndarray

    def states(self, fugacities):
        f = np.asarray(fugacities, dtype=float)
        q = mr_msl(f, *self.parameters.T)
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])), axis=-1)
        return q, outside

    def __call__(self, fugacities):
        if np.shape(fugacities) != (2,):
            raise ValueError("Supply two component fugacities in bar for this prediction.")
        q, outside = self.states(fugacities)
        return float(q[0]), float(q[1]), bool(outside)


def train(workflow, pure):
    """Fit two independent pure-component isotherms and return their binary predictor."""
    if workflow not in {"MREL", "MR_MSL"}:
        raise ValueError(f"Unknown multiregion workflow: {workflow!r}")
    key = data_key(pure)
    if workflow == "MR_MSL":
        params = np.array([fit_multisite_pure(f, q) for f, q in key])
        windows = np.array([(f[0], f[-1]) for f, _ in key])
        return MultiregionMSL(params, windows)
    fits = [fit_pure("langmuir", f, q) for f, q in key]
    capacities, affinities = np.array([fit.parameters for fit in fits]).T
    bounds = np.array([(fit.f_min, fit.f_max) for fit in fits])

    def predict(fugacities):
        f = np.asarray(fugacities, dtype=float)
        if f.shape != (2,):
            raise ValueError("Supply two component fugacities in bar for this prediction.")
        q = mrel(f, capacities, affinities)
        outside = np.any((f > 0) & ((f < bounds[:, 0]) | (f > bounds[:, 1])))
        return float(q[0]), float(q[1]), bool(outside)

    return predict
