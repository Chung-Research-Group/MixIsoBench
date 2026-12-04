"""Hüttig multilayer isotherm extended to gas mixtures.

Jabłoński and Paderewski, Monatsh. Chem. 112, 533 (1981), DOI 10.1007/BF00901833.

Pure gas, eq 1 (Hüttig):

    theta = a p (1 + b p) / (1 + a p)

Layers of the mixture, eqs 7 to 9, with A = sum_j a_j p_j and B = sum_j b_j p_j:

    theta_i,1 = a_i p_i / (1 + A)
    theta_i,m = [A / (1 + A)] [B / (1 + B)]**(m - 2) [b_i p_i / (1 + B)]      (m >= 2)

Sum over an infinite number of layers, eq 11 (workflow Huttig_layerwise):

    theta_i = (a_i p_i + b_i p_i A) / (1 + A)

With the added assumption of eq 12, that each layer has the composition of the first layer, eq 13
(workflow Huttig_mixture). The paper states that this is the equation of Gonzalez and Holland:

    theta_i = a_i p_i (1 + B) / (1 + A)

a_i is the ratio of the rate constants of adsorption and desorption in the first layer and b_i the same ratio
in the higher layers (eq 6). The paper does not say that the equations are thermodynamically consistent. With
one capacity for both gases, d(q1)/d(ln f2) = d(q2)/d(ln f1) only if a_1 b_2 = a_2 b_1.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares, nnls

from ..core._cohort_fit import data_key

# Workflow: the printed equation that gives the component coverage.
FORMS = {"Huttig_mixture": "first_layer_composition", "Huttig_layerwise": "layerwise"}
IDS = frozenset(FORMS)
# The fit is rejected if a * (largest fugacity) is outside this range: the data then do not identify a.
LOG_AFFINITY_RANGE = (-9., 25.)


def huttig_loading(fugacity, capacity, first, higher):
    """Eq 1 times the monolayer capacity: q = q_m a f (1 + b f) / (1 + a f)."""
    f = np.asarray(fugacity, dtype=float)
    return capacity * first * f * (1. + higher * f) / (1. + first * f)


def fit_huttig(fugacity, loading):
    """Fit (q_m, a, b) of one gas to absolute loading residuals at one temperature.

    Convention of this module (the paper has no fit rule): at a fixed a the two coefficients q_m and q_m b enter
    linearly and are found by nonnegative least squares, so that b = 0 (the Langmuir isotherm) is permitted.
    """
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if len(np.unique(f)) < 4 or np.max(q) <= 0:
        raise ValueError("Hüttig fitting needs four distinct positive fugacities and positive uptake.")
    f_scale, q_scale = f.max(), q.max()
    x, target = f / f_scale, q / q_scale
    line = x * (x @ target) / (x @ x)
    if np.allclose(line, target, rtol=1e-10, atol=1e-12):
        raise ValueError("A linear pure-component isotherm does not identify the Hüttig monolayer capacity.")

    def linear_problem(log_a):
        occupied = np.exp(log_a - np.logaddexp(0., log_a + np.log(x))) * x          # a x / (1 + a x)
        design = np.column_stack((occupied, occupied * x))
        coefficients, _ = nnls(design, target)
        return coefficients, design @ coefficients - target

    best = None
    for start in (-6., -3., -1., 0., 1., 3., 6., 12.):
        trial = least_squares(lambda v: linear_problem(v[0])[1], [start], bounds=([-30.], [30.]),
                              x_scale=1., ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
        if trial.success and np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
    if best is None:
        raise ValueError("Hüttig fitting did not converge.")
    log_a = float(best.x[0])
    (capacity, product), _ = linear_problem(log_a)
    if capacity <= 0 or not LOG_AFFINITY_RANGE[0] < log_a < LOG_AFFINITY_RANGE[1]:
        raise ValueError("The pure-component isotherm does not identify the Hüttig monolayer capacity and first-layer constant.")
    return capacity * q_scale, np.exp(log_a) / f_scale, product / capacity / f_scale


@dataclass(frozen=True)
class HuttigMixture:
    """Rows of parameters are (q_m mol/kg, a per bar, b per bar). form is a value of FORMS."""

    parameters: np.ndarray
    windows: np.ndarray
    form: str = "first_layer_composition"

    def __post_init__(self):
        p = np.asarray(self.parameters, dtype=float)
        if (p.shape != (2, 3) or not np.isfinite(p).all() or np.any(p[:, :2] <= 0) or np.any(p[:, 2] < 0)
                or self.form not in FORMS.values()):
            raise ValueError("Hüttig needs q_m > 0, a > 0 and b >= 0 for two gases and a known form.")

    def coverage(self, partial_f_bar):
        """Coverage of each gas in monolayers: eq 13 (first_layer_composition) or eq 11 (layerwise)."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        _, first, higher = np.asarray(self.parameters, dtype=float).T
        lower, upper = first * f, higher * f
        if self.form == "layerwise":
            return (lower + upper * lower.sum()) / (1. + lower.sum())
        return lower * (1. + upper.sum()) / (1. + lower.sum())

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        # Convention: each gas keeps the monolayer capacity of its own pure-component fit, q_i = q_m,i theta_i.
        loading = np.asarray(self.parameters, dtype=float)[:, 0] * self.coverage(f)
        if not np.isfinite(loading).all():
            raise ValueError("Hüttig loading exceeds its finite numerical range.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both pure gases independently at one temperature and return the mixture model."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Hüttig workflow {workflow!r}.")
    key = data_key(pure)
    parameters = np.asarray([fit_huttig(np.asarray(f), np.asarray(q)) for f, q in key])
    windows = np.asarray([(f[0], f[-1]) for f, q in key])
    return HuttigMixture(parameters, windows, FORMS[workflow])
