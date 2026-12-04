"""Simplified ideal adsorbed solution with the pure standard states at equal loading.

Kidnay and Myers, AIChE J. 12, 981 (1966), DOI 10.1002/aic.690120525.

The method replaces the equal spreading pressure of the ideal adsorbed solution by an equal amount adsorbed
of the pure gases. Eqs 3 to 9 of the paper for two gases, with the partial fugacity f_i in place of P y_i:

    f_1 = P0_1 x_1                      (3)
    f_2 = P0_2 (1 - x_1)                (4)
    P0_1 = P0_1(n0_1), P0_2 = P0_2(n0_2)    (5, 6)  the inverse pure-component isotherms
    n_t = n0_1 = n0_2                   (7)
    n_1 = x_1 n_t, n_2 = (1 - x_1) n_t  (8, 9)

The total loading n_t is the root of f_1 / P0_1(n_t) + f_2 / P0_2(n_t) = 1. It lies between the two pure
loadings at the total fugacity (step 1 of the procedure of the paper).

The paper states that the method is thermodynamically consistent, and then equal to the ideal adsorbed
solution, only if the spreading pressures of the pure gases are equal at equal loading. This is true if the
pure-component isotherms coincide after a shift along the axis of log pressure. For other isotherms the method is an
approximation that does not satisfy the Gibbs adsorption equation.

The comment of Tsuchiya, AIChE J. 14, 351 (1968), DOI 10.1002/aic.690140225, does not change an equation.

Fugacity is in bar and loading in mol/kg.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq

from ..core.models import fit_pure

IDS = {"KidnayMyers"}


@dataclass(frozen=True)
class DualSite:
    """q = q_a b_a f / (1 + b_a f) + q_b b_b f / (1 + b_b f) with parameters (q_a, b_a, q_b, b_b).

    q_b = 0 gives the Langmuir isotherm.
    """

    parameters: tuple

    def __post_init__(self):
        values = tuple(float(v) for v in self.parameters)
        if (len(values) != 4 or not all(math.isfinite(v) for v in values)
                or values[0] <= 0 or values[1] <= 0 or values[2] < 0 or values[3] <= 0):
            raise ValueError("The dual-site Langmuir isotherm requires finite q_a > 0, b_a > 0, q_b >= 0 and b_b > 0.")
        object.__setattr__(self, "parameters", values)

    @property
    def capacity(self):
        return self.parameters[0] + self.parameters[2]

    def loading(self, fugacity):
        q_a, b_a, q_b, b_b = self.parameters
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        q = q_a * b_a * f / (1. + b_a * f) + q_b * b_b * f / (1. + b_b * f)
        return float(q) if q.ndim == 0 else q

    def reciprocal_fugacity(self, loading):
        """1 / P0(n) of eqs 5 and 6. It is zero at and above the saturation capacity.

        P0 is the positive root of (m - n) b_a b_b P**2 + [q_a b_a + q_b b_b - n (b_a + b_b)] P - n = 0.
        """
        q_a, b_a, q_b, b_b = self.parameters
        if not loading > 0:
            raise ValueError("The loading must be positive.")
        if loading >= q_a + q_b:
            return 0.
        curvature = (q_a + q_b - loading) * b_a * b_b
        slope = q_a * b_a + q_b * b_b - loading * (b_a + b_b)
        root = math.sqrt(slope * slope + 4. * curvature * loading)
        # Two forms of the same root. Each has no difference of close numbers on its side of slope = 0.
        return (slope + root) / (2. * loading) if slope >= 0 else 2. * curvature / (root - slope)


@dataclass(frozen=True)
class EqualLoading:
    """Eqs 3 to 9 for two gases. windows holds the fitted fugacity range of each gas."""

    isotherms: tuple
    windows: np.ndarray

    def total_loading(self, partial_f_bar):
        """n_t of eq 7 for two present gases."""
        f = np.asarray(partial_f_bar, dtype=float)
        low, high = sorted(float(gas.loading(f.sum())) for gas in self.isotherms)

        def closure(n):
            return sum(v * gas.reciprocal_fugacity(n) for v, gas in zip(f, self.isotherms)) - 1.

        # The closure decreases with n. It is not negative at the lower pure-component loading and not positive at the higher.
        if high <= low or closure(low) <= 0:
            return low
        if closure(high) >= 0:
            return high
        return brentq(closure, low, high, xtol=1e-300, rtol=8.9e-16, maxiter=200)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading = np.zeros(2)
        reference = np.full(2, np.nan)
        present = f > 0
        if present.all():
            total = self.total_loading(f)
            inverse = np.array([gas.reciprocal_fugacity(total) for gas in self.isotherms])
            loading = f * inverse * total                                   # eqs 3, 4, 8 and 9
            with np.errstate(divide="ignore"):
                reference = 1. / inverse
        elif present.any():
            i = int(np.argmax(present))
            loading[i], reference[i] = self.isotherms[i].loading(f[i]), f[i]
        # A gas with a capacity below n_t has an infinite reference fugacity and no loading. The flag is set.
        outside = np.any(present & ((reference < self.windows[:, 0] * (1 - 1e-10))
                                    | (reference > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature. The flag reports a pure reference fugacity outside the fitted range.

    Convention that the paper does not fix: the paper reads the pure-component isotherms from graphs. Here each pure
    isotherm is the dual-site Langmuir fit of the package (absolute loading residuals), the same fit as in
    the workflow IAST_DSL. Its inverse is the root of a quadratic equation.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown Kidnay and Myers workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    isotherms, windows = [], []
    for f, q in pure:
        f = np.asarray(f, dtype=float)
        if f.ndim != 1 or len(np.unique(f[f > 0])) < 4:
            raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
        try:
            fitted = fit_pure("dsl", f, q)
        except RuntimeError as error:
            raise ValueError(str(error)) from error
        isotherms.append(DualSite(fitted.parameters))
        windows.append((fitted.f_min, fitted.f_max))
    return EqualLoading(tuple(isotherms), np.asarray(windows))
