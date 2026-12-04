"""Jovanović isotherm for gas mixtures, monolayer and multilayer.

Jabłoński, Monatsh. Chem. 115, 419 (1984), DOI 10.1007/BF00810002.

Pure gas: theta = 1 - exp(-a p) (eq 1, monolayer) and theta = [1 - exp(-a p)] exp(b p) (eq 2, multilayer).

Mixture, with A = sum_j a_j p_j and B = sum_j b_j p_j:

    theta_i = (a_i p_i / A) [1 - exp(-A)]                 eq 10, monolayer (workflow Jovanovic_mixture)
    theta_i = (a_i p_i / A) [1 - exp(-A)] exp(B)          eq 14, multilayer (workflow Jovanovic_multilayer)

Eq 14 uses the Hüttig mechanism for the higher layers, b_i for all layers above the first (eq 12) and the
composition of the first layer in each layer (eq 13). The paper states that eqs 10 and 14 have the form of the
equations of Jaroniec (Chem. zvesti 29, 512 (1975) and 30, 658 (1976)). It does not say that the equations are
thermodynamically consistent. With one capacity for both gases eq 10 is reciprocal (it is then IAST of the two
pure-component isotherms) and eq 14 is reciprocal only if a_1 b_2 = a_2 b_1.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares

from ..core._cohort_fit import data_key

# Workflow: True if the pure-component fit has the multilayer constant b of eq 2.
FORMS = {"Jovanovic_mixture": False, "Jovanovic_multilayer": True}
IDS = frozenset(FORMS)
# The fit is rejected if a * (largest fugacity) is below this value: the isotherm is then a line.
SMALLEST_REACH = 1e-4
# Largest b * (largest fugacity) of a pure-component fit.
LARGEST_GROWTH = 30.


def jovanovic_loading(fugacity, capacity, first, higher=0.):
    """Eq 2 times the monolayer capacity: q = q_m [1 - exp(-a f)] exp(b f). higher = 0 gives eq 1."""
    f = np.asarray(fugacity, dtype=float)
    return capacity * -np.expm1(-first * f) * np.exp(higher * f)


def fit_jovanovic(fugacity, loading, multilayer):
    """Fit (q_m, a, b) of one gas to absolute loading residuals at one temperature. b = 0 if not multilayer.

    Convention of this module (the paper has no fit rule): q_m is the linear least-squares value at each trial
    (a, b), and b >= 0.
    """
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if len(np.unique(f)) < 4 or np.max(q) <= 0:
        raise ValueError("Jovanović fitting needs four distinct positive fugacities and positive uptake.")
    f_scale, q_scale = f.max(), q.max()
    x, target = f / f_scale, q / q_scale
    line = x * (x @ target) / (x @ x)
    if np.allclose(line, target, rtol=1e-10, atol=1e-12):
        raise ValueError("A linear pure-component isotherm does not identify the Jovanović monolayer capacity.")

    def shape(v):
        growth = v[1] if multilayer else 0.
        return -np.expm1(-np.exp(v[0]) * x) * np.exp(growth * x)

    def capacity(v):
        curve = shape(v)
        return float(curve @ target / (curve @ curve))

    def residual(v):
        return shape(v) * capacity(v) - target

    lower, upper = ([-30., 0.], [30., LARGEST_GROWTH]) if multilayer else ([-30.], [30.])
    best = None
    for log_a in (-4., -1., 0., 1., 3., 6.):
        for growth in ((0., 0.3, 2.) if multilayer else (0.,)):
            start = [log_a, growth] if multilayer else [log_a]
            trial = least_squares(residual, start, bounds=(lower, upper), x_scale=1.,
                                  ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
            if trial.success and np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
                best = trial
    if best is None:
        raise ValueError("Jovanović fitting did not converge.")
    reach = float(np.exp(best.x[0]))
    if reach < SMALLEST_REACH or capacity(best.x) <= 0:
        raise ValueError("The pure-component isotherm does not identify the Jovanović monolayer capacity.")
    growth = float(best.x[1]) if multilayer else 0.
    return capacity(best.x) * q_scale, reach / f_scale, growth / f_scale


@dataclass(frozen=True)
class JovanovicMixture:
    """Rows of parameters are (q_m mol/kg, a per bar, b per bar). b = 0 for both gases gives eq 10."""

    parameters: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.parameters, dtype=float)
        if p.shape != (2, 3) or not np.isfinite(p).all() or np.any(p[:, :2] <= 0) or np.any(p[:, 2] < 0):
            raise ValueError("Jovanović needs q_m > 0, a > 0 and b >= 0 for two gases.")

    def coverage(self, partial_f_bar):
        """Eq 14: (a_i p_i / A) [1 - exp(-A)] exp(B). With b = 0 this is eq 10."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        _, first, higher = np.asarray(self.parameters, dtype=float).T
        lower = first * f
        total = lower.sum()
        # [1 - exp(-A)] / A is 1 at A = 0.
        filled = -np.expm1(-total) / total if total > 0 else 1.
        return lower * filled * np.exp(higher @ f)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        # Convention: each gas keeps the monolayer capacity of its own pure-component fit, q_i = q_m,i theta_i.
        loading = np.asarray(self.parameters, dtype=float)[:, 0] * self.coverage(f)
        if not np.isfinite(loading).all():
            raise ValueError("Jovanović loading exceeds its finite numerical range.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both pure gases independently at one temperature and return the mixture model."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Jovanović workflow {workflow!r}.")
    key = data_key(pure)
    parameters = np.asarray([fit_jovanovic(np.asarray(f), np.asarray(q), FORMS[workflow]) for f, q in key])
    windows = np.asarray([(f[0], f[-1]) for f, q in key])
    return JovanovicMixture(parameters, windows)
