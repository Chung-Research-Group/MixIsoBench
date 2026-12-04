"""Bilayer mixture adsorption from single and double associates normal to a homogeneous surface.

Jaroniec, Colloid Polym. Sci. 256, 1089 (1978), DOI 10.1007/BF01638300, eqs 3 and 12 to 21, 28 and 29.

Reactions (eqs 12 and 13): A + S = A1 (K_A), B + S = B1 (K_B), A1 + A = A1A (L_A1A), B1 + B = B1B (L_B1B),
A1 + B = A1B (L_A1B) and B1 + A = B1A (L_B1A). Mass action (eqs 3 and 14), with theta the covered fraction of
the sites:

    theta_A1 = K_A p_A (1 - theta)            theta_A1A = L_A1A theta_A1 p_A      theta_A1B = L_A1B theta_A1 p_B
    theta_B1 = K_B p_B (1 - theta)            theta_B1B = L_B1B theta_B1 p_B      theta_B1A = L_B1A theta_B1 p_A

Total adsorption in monolayers (eqs 18 to 20), with D = L_A1B K_A + L_B1A K_B:

    theta_M = [K_A p_A + K_B p_B + 2 (L_A1A K_A p_A**2 + L_B1B K_B p_B**2 + D p_A p_B)]
              / [1 + K_A p_A + K_B p_B + L_A1A K_A p_A**2 + L_B1B K_B p_B**2 + D p_A p_B]

Pure gas (eq 21): theta_M = K p (1 + 2 L p) / (1 + K p (1 + L p)).

The constant D needs mixture data in the general model. The paper gives one closure from the pure-component constants,
the assumption of Gonzalez and Holland (eq 28): L_A1A = L_B1A and L_B1B = L_A1B. Then (eq 29):

    theta_M = (K_A p_A + K_B p_B) (1 + 2 L_A p_A + 2 L_B p_B) / [1 + (K_A p_A + K_B p_B) (1 + L_A p_A + L_B p_B)]

This module uses eq 29. The paper prints only the total coverage. The loading of each gas here is the count of
its molecules in the associates of eqs 3 and 14 (A1A holds two molecules of A; A1B and B1A hold one of each):

    n_A / N_m = theta_A1 + 2 theta_A1A + theta_A1B + theta_B1A

The same loadings are p_i d(ln Xi)/d(p_i) of the site partition function Xi (the denominator of eq 20), so the
model obeys d(q1)/d(ln f2) = d(q2)/d(ln f1).
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

from ..core._cohort_fit import data_key

IDS = frozenset({"Jaroniec_associates"})
# A fit with a monolayer capacity above this multiple of the largest loading does not identify the capacity.
LARGEST_CAPACITY = 100.


def associate_coverages(fugacity, first, second, cross=None):
    """Coverages of the six associates of eqs 3 and 14 and the free fraction 1 - theta.

    first is (K_A, K_B), second is (L_A1A, L_B1B) and cross is (L_A1B, L_B1A). Without cross the closure of eq 28
    is used: L_A1B = L_B1B and L_B1A = L_A1A.
    """
    f = np.asarray(fugacity, dtype=float)
    k, l = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    l_ab, l_ba = (l[1], l[0]) if cross is None else cross
    single = k * f                                                   # theta_A1 and theta_B1 over (1 - theta)
    same = l * f * single                                            # theta_A1A and theta_B1B over (1 - theta)
    mixed = np.array([l_ab * single[0] * f[1], l_ba * single[1] * f[0]])        # theta_A1B and theta_B1A
    free = 1. / (1. + single.sum() + same.sum() + mixed.sum())       # eq 17 solved for 1 - theta
    return {"A1": single[0] * free, "B1": single[1] * free, "A1A": same[0] * free, "B1B": same[1] * free,
            "A1B": mixed[0] * free, "B1A": mixed[1] * free, "free": free}


def bilayer_coverage(fugacity, first, second):
    """Pure gas, eq 21: K p (1 + 2 L p) / (1 + K p (1 + L p)), in monolayers."""
    f = np.asarray(fugacity, dtype=float)
    return first * f * (1. + 2. * second * f) / (1. + first * f * (1. + second * f))


def fit_pair(pure):
    """Fit (N_m, K_A, L_A, K_B, L_B) to the two pure-component isotherms together, with absolute loading residuals.

    Convention of this module (the paper has no fit rule): the two gases share the monolayer capacity N_m,
    because the model has one lattice of sites. N_m is the linear least-squares value at each trial (K, L).
    """
    data = [(np.asarray(f), np.asarray(q)) for f, q in pure]
    if any(len(np.unique(f)) < 4 or q.max() <= 0 for f, q in data):
        raise ValueError("Each pure-component isotherm needs four distinct positive fugacities and positive uptake.")
    f_scale = max(f.max() for f, _ in data)
    q_scale = max(q.max() for _, q in data)
    scaled = [(f / f_scale, q / q_scale) for f, q in data]
    target = np.concatenate([q for _, q in scaled])
    if all(np.allclose(x * (x @ q) / (x @ x), q, rtol=1e-10, atol=1e-12) for x, q in scaled):
        raise ValueError("Two linear pure-component isotherms do not identify the monolayer capacity.")

    def coverage(v):
        return np.concatenate([bilayer_coverage(x, math.exp(v[2 * i]), math.exp(v[2 * i + 1]))
                               for i, (x, _) in enumerate(scaled)])

    def capacity(v):
        theta = coverage(v)
        return float(theta @ target / (theta @ theta))

    def residual(v):
        theta = coverage(v)
        return theta * (theta @ target / (theta @ theta)) - target

    henry = [max((q[q > 0] / x[q > 0]).max(), 1e-12) for x, q in scaled]
    bounds = ([-40., -40.] * 2, [40., 15.] * 2)
    best = None
    for guess in (1.2, 3.):
        for higher_a in (-20., -2., 1.):
            for higher_b in (-20., -2., 1.):
                start = [math.log(henry[0] / guess), higher_a, math.log(henry[1] / guess), higher_b]
                trial = least_squares(residual, np.clip(start, bounds[0], bounds[1]), bounds=bounds,
                                      x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=600)
                # A trial that stops at the evaluation limit in a flat valley is kept: the capacity test follows.
                if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
                    best = trial
            if best is not None and best.cost < 1e-22:
                break
    if best is None:
        raise ValueError("The bilayer associate model did not fit the pure-component isotherms.")
    monolayer = capacity(best.x)
    if not 0. < monolayer < LARGEST_CAPACITY:
        raise ValueError("The pure-component isotherms are too close to lines: they do not identify the monolayer capacity.")
    first = np.exp(best.x[[0, 2]]) / f_scale
    second = np.exp(best.x[[1, 3]]) / f_scale
    return monolayer * q_scale, first, second


@dataclass(frozen=True)
class AssociateBilayer:
    """capacity is N_m (mol/kg), first is (K_A, K_B) and second is (L_A, L_B), both per bar."""

    capacity: float
    first: np.ndarray
    second: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        k, l = np.asarray(self.first, dtype=float), np.asarray(self.second, dtype=float)
        if (k.shape != (2,) or l.shape != (2,) or not np.isfinite(k).all() or not np.isfinite(l).all()
                or not math.isfinite(self.capacity) or self.capacity <= 0 or np.any(k <= 0) or np.any(l < 0)):
            raise ValueError("The associate model needs N_m > 0, K > 0 and L >= 0 for two gases.")

    def coverage(self, partial_f_bar):
        """Molecules of each gas for each site, from the associates of eqs 3 and 14 with the closure of eq 28."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        lower, upper = self.first * f, self.second * f
        occupied = lower.sum() * (1. + upper.sum())
        # K_i p_i (1 + sum L p) counts A1, A1A and A1B; L_i p_i sum K p counts A1A and B1A.
        return (lower * (1. + upper.sum()) + upper * lower.sum()) / (1. + occupied)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        loading = self.capacity * self.coverage(f)
        if not np.isfinite(loading).all():
            raise ValueError("The associate model loading exceeds its finite numerical range.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both pure gases with one monolayer capacity and return the mixture model of eq 29."""
    if workflow not in IDS:
        raise ValueError(f"Unknown associate workflow {workflow!r}.")
    key = data_key(pure)
    capacity, first, second = fit_pair(key)
    windows = np.asarray([(f[0], f[-1]) for f, q in key])
    return AssociateBilayer(capacity, first, second, windows)
