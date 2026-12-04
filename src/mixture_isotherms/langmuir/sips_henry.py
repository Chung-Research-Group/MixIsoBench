"""Dry extended Sips–Henry baseline with species-specific competitive powers.

Fugacity is in bar and absolute loading is in mol/kg. See the model notes
for the distinction between this convention and the CALF-20 wet correction.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares, nnls
from scipy.special import expit

from ..core._cohort_fit import data_key

IDS = frozenset({"SipsHenry_dry"})


def _fit_component(f, q):
    if len(np.unique(f)) < 4 or np.max(q) <= 0:
        raise ValueError("Sips–Henry fitting needs four distinct positive fugacities and positive uptake.")
    f_scale, q_scale = max(f), max(q)
    scaled_f, scaled_q = f / f_scale, q / q_scale
    log_f = np.log(scaled_f)
    henry_fit = scaled_f * (scaled_f @ scaled_q) / (scaled_f @ scaled_f)
    if np.allclose(henry_fit, scaled_q, rtol=1e-10, atol=1e-12):
        raise ValueError("A linear pure-component isotherm does not identify a Sips competition parameter.")

    # At fixed affinity and exponent the Sips capacity and linear slope
    # enter linearly. Both may reach exactly zero for a one-term isotherm.
    def linear_problem(v):
        affinity_log, exponent = v
        design = np.column_stack((expit(exponent * (affinity_log + log_f)), scaled_f))
        coefficients, _ = nnls(design, scaled_q)
        return coefficients, design @ coefficients - scaled_q

    best = None
    for exponent in (.6, 1., 2., 4.):
        start = (np.clip(-np.median(log_f), -79., 79.), exponent)
        trial = least_squares(lambda v: linear_problem(v)[1], start,
                              bounds=([-80., .05], [80., 12.]), max_nfev=300,
                              ftol=1e-11, xtol=1e-11, gtol=1e-11)
        if trial.success and (best is None or trial.cost < best.cost):
            best = trial
    if best is None:
        raise ValueError("Sips–Henry fitting did not converge.")
    (capacity, slope), _ = linear_problem(best.x)
    if capacity == 0:
        raise ValueError("The pure-component fit provides no Sips capacity to identify competition.")
    return capacity*q_scale, np.exp(best.x[0])/f_scale, best.x[1], slope*q_scale/f_scale


@dataclass(frozen=True)
class DrySipsHenry:
    """Rows of parameters are (Q mol/kg, b per bar, exponent, K mol/kg/bar)."""

    parameters: np.ndarray
    windows: np.ndarray

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        capacity, affinity, exponent, slope = self.parameters.T
        with np.errstate(divide="ignore"):
            log_weight = exponent * (np.log(affinity) + np.log(f))
        log_denom = np.logaddexp(0., np.logaddexp.reduce(log_weight))
        loading = capacity * np.exp(log_weight - log_denom) + slope * f
        if not np.isfinite(loading).all():
            raise ValueError("Sips–Henry loading exceeds its finite numerical range.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Independently fit both unary species of a dry binary pair at one T."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Sips–Henry workflow {workflow!r}.")
    key = data_key(pure)
    pars = np.asarray([_fit_component(np.asarray(f), np.asarray(q)) for f, q in key])
    windows = np.asarray([(f[0], f[-1]) for f, q in key])
    return DrySipsHenry(pars, windows)
