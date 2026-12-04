"""IAST with the UNILAN pure-component isotherm (Honig and Reyerson, DOI 10.1021/j150493a027).

UNILAN is the Langmuir isotherm averaged over a uniform distribution of ln(affinity) with half-width s.
Richter, Schütz and Myers used it as one of three pure-component isotherms in IAST, DOI 10.1016/0009-2509(89)80003-X.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit, spence

from ..core._solution import IASTModel

IDS = {"IAST_U"}
# Below this half-width the series in s replaces the difference of two close terms.
SERIES_BELOW = 1e-3


def _softplus(v):
    return np.logaddexp(0., v)


def _potential(v):
    """Integral of ln(1 + exp(v)) dv from -infinity, equal to -Li2(-exp(v))."""
    return -spence(1. + np.exp(v))


@dataclass(frozen=True)
class Unilan:
    """q = (m / 2s) ln[(c + f exp(s)) / (c + f exp(-s))].

    m is the capacity (mol/kg), c the fugacity of half coverage at s = 0 (bar) and s >= 0 the half-width
    of the uniform distribution of ln(affinity). s = 0 is the Langmuir isotherm q = m f / (c + f).
    """

    capacity: float
    centre: float
    width: float

    def __post_init__(self):
        if (not all(math.isfinite(p) for p in (self.capacity, self.centre, self.width))
                or self.capacity <= 0 or self.centre <= 0 or self.width < 0):
            raise ValueError("UNILAN requires m > 0, c > 0 and s >= 0, all finite.")

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        u, s, m = logf - math.log(self.centre), self.width, self.capacity
        if s < SERIES_BELOW:
            theta = float(expit(u))
            curve = theta * (1. - theta)
            return (m * (theta + s * s * curve * (1. - 2. * theta) / 6.),
                    m * (curve + s * s * curve * (1. - 6. * curve) / 6.),
                    m * (float(_softplus(u)) + s * s * curve / 6.))
        scale = m / (2. * s)
        return (float(scale * (_softplus(u + s) - _softplus(u - s))),
                float(scale * (expit(u + s) - expit(u - s))),
                float(scale * (_potential(u + s) - _potential(u - s))))

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        with np.errstate(divide="ignore"):
            u = np.log(f) - math.log(self.centre)
        if self.width < SERIES_BELOW:
            q = self.capacity * expit(u)
        else:
            q = self.capacity / (2. * self.width) * (_softplus(u + self.width) - _softplus(u - self.width))
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_unilan(fugacity, loading):
    """Fit one pure-component isotherm to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    f_scale, q_scale = f.max(), q.max()
    u, target = np.log(f / f_scale), q / q_scale

    def residual(v):
        log_m, log_c, s = v
        shifted = u - log_c
        if s < SERIES_BELOW:
            return math.exp(log_m) * expit(shifted) - target
        return math.exp(log_m) / (2. * s) * (_softplus(shifted + s) - _softplus(shifted - s)) - target

    bounds = ([-2., -30., 0.], [12., 12., 15.])
    best = None
    for s_start in (0.1, 1.5, 4., 8.):
        for log_c in (-6., -2., 0., 2.):
            result = least_squares(residual, [0.3, log_c, s_start], bounds=bounds, x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=800)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("UNILAN pure-component fit did not converge.")
    log_m, log_c, s = best.x
    return Unilan(math.exp(log_m) * q_scale, math.exp(log_c) * f_scale, float(s))


def train(workflow, pure, calibration=None):
    """Train IAST with UNILAN pure-component fits. The flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown UNILAN workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    model = IASTModel([fit_unilan(f, q) for f, q in pure])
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
