"""Single-temperature MSAM fits at an independently supplied wall-volume fraction."""

import math
from numbers import Real

import numpy as np
from scipy.optimize import least_squares

from .msam import MSAMModel, MSAMPure
from ..lattice.vacancy import _training_data

IDS = frozenset({"MSAM_Jensen"})


def _wall_fraction(value):
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, Real)
            or not math.isfinite(value) or not 0 < value <= 1):
        raise ValueError("MSAM requires an independently supplied wall_fraction in (0, 1].")
    return float(value)


def fit_pure(series, wall_fraction):
    """Fit equations 2–4 by unweighted least squares in loading at one temperature."""
    r = _wall_fraction(wall_fraction)
    # With R=1 the far space has zero capacity and K_II drops out of the equations.
    f, q = _training_data(series, 3 if r == 1 else 4)
    fscale, qscale = float(max(f)), float(max(q))
    p, n = f / fscale, q / qscale
    linear = p * (p @ n) / (p @ p)
    if np.max(np.abs(linear - n)) < 1e-12:
        raise ValueError("Pure-component isotherm is linear over the supplied range; MSAM capacity is undetermined.")
    positive = n > 0
    h = math.log(np.median(n[positive][:3] / p[positive][:3]))

    def decode(v, compressible):
        near = math.exp(v[0])
        far = near if r == 1 else math.exp(v[1])
        capacity = math.exp(v[1 if r == 1 else 2])
        kappa = math.expm1(v[-1]) if compressible else 0.
        return MSAMPure(near, far, capacity, kappa)

    def solve(compressible):
        # Use dimensionless coefficients. Include a fit on the exact kappa=0
        # boundary; a logarithm of kappa alone could never reach that limit.
        lower = [h-24] if r == 1 else [h-24, h-24]
        upper = [h+24] if r == 1 else [h+24, h+24]
        lower += [-24]
        upper += [24]
        if compressible:
            lower += [0.]
            upper += [24.]
        best = None
        for far_factor in ([1.] if r == 1 else [.03, .3, 1., 8.]):
            # Compression can lift the largest observed loading well above a.
            capacities = (1., .25, 3.) if compressible else (1., 3.)
            for capacity in capacities:
                start = [h] if r == 1 else [h, h + math.log(far_factor)]
                start += [math.log(capacity)]
                if compressible:
                    start += [math.log1p(2. if capacity < 1. else .15)]
                result = least_squares(lambda v: decode(v, compressible).loading(p, r) - n,
                                       start, bounds=(lower, upper), x_scale="jac",
                                       gtol=1e-13, xtol=1e-13, ftol=1e-13, max_nfev=650)
                if not result.success or not math.isfinite(result.cost):
                    continue
                if best is None or result.cost < best.cost:
                    best = result
                if best.cost <= 1e-24:
                    return best
        return best

    boundary = solve(False)
    full = None if boundary is not None and boundary.cost <= 1e-24 else solve(True)
    # Keep the simpler form when the fitted residuals agree numerically.
    compressible = full is not None and (boundary is None or
                   full.cost + max(1e-24, boundary.cost * 1e-10) < boundary.cost)
    fit = full if compressible else boundary
    if fit is None:
        raise ValueError("MSAM pure-component isotherm fit did not converge.")
    singular = np.linalg.svd(fit.jac, compute_uv=False)
    if np.any(fit.active_mask) or singular[-1] <= singular[0] * np.sqrt(np.finfo(float).eps):
        raise ValueError("Pure-component isotherm does not resolve the MSAM parameters at this wall fraction.")
    scaled = decode(fit.x, compressible)
    return MSAMPure(scaled.henry_near*qscale/fscale, scaled.henry_far*qscale/fscale,
                    scaled.capacity*qscale, scaled.compressibility/fscale)


def train(workflow, pure, *, model_inputs):
    """Fit both gases at one T. Return component loadings and a reference-pressure range flag."""
    if workflow != "MSAM_Jensen":
        raise ValueError(f"Unknown MSAM workflow: {workflow}")
    if not isinstance(model_inputs, dict) or set(model_inputs) != {"wall_fraction"}:
        raise ValueError("MSAM_Jensen requires model inputs with the single parameter wall_fraction.")
    r = _wall_fraction(model_inputs["wall_fraction"])
    if len(pure) != 2:
        raise ValueError("MSAM_Jensen requires two pure-component isotherms.")
    fits = [fit_pure(series, r) for series in pure]
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((min(f[f > 0]), max(f)))
    model = MSAMModel(fits, r)

    def predict(partial_f_bar):
        state = model.state(partial_f_bar)
        outside = any(
            math.isfinite(p0) and (p0 < lo*(1-1e-10) or p0 > hi*(1+1e-10))
            for space in ("P0_near", "P0_far")
            for p0, (lo, hi) in zip(state[space], windows)
        )
        return float(state["n"][0]), float(state["n"][1]), outside

    return predict
