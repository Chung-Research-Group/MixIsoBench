"""Explicit binary isotherm of the ideal adsorbed solution for a quadratic and a BET or Langmuir isotherm.

Tarafder and Mazzotti, Chem. Eng. Technol. 35, 102 (2012), DOI 10.1002/ceat.201100274.

The paper treats pure-component isotherms with a logarithmic integral of q/c (eqs 13 to 16): Langmuir, anti-Langmuir,
quadratic and BET. If the two gases have the same parameter q_s, the equal spreading pressure (eq 4) is an
algebraic equation for the adsorbed fraction z_1. For gas 1 with the quadratic isotherm (eq 17) and gas 2
with the BET isotherm (eq 18),

    q0_1 = q_s (K1a + 2 K1b c) c / (1 + K1a c + K1b c**2)
    q0_2 = q_s K2a c / [(1 - K2b c) (1 - K2b c + K2a c)]

the fraction is the positive root of a quadratic equation (eqs 21 and 22):

    z_1 / c_1 = {(K1a (1 - K2b c_2) - K1b c_1) + sqrt[(K1a (1 - K2b c_2) - K1b c_1)**2
                 + 4 K1b (K1a c_1 + K2a c_2) (1 - K2b c_2)]} / [2 (K1a c_1 + K2a c_2)]

and the total loading follows from eq 5 with c0_i = c_i / z_i (eq 23):

    q_t = q_s / { z_1 (z_1**2 + K1a c_1 z_1 + K1b c_1**2) / [(K1a z_1 + 2 K1b c_1) c_1]
                  + (z_2 - K2b c_2) (z_2 - K2b c_2 + K2a c_2) / (K2a c_2) },   q_i = q_t z_i  (eq 12)

K2b = 0 gives the quadratic and Langmuir pair (eqs 24 and 25). K2a = K2b gives the quadratic and
anti-Langmuir pair (eqs 26 and 27). The paper writes the equations for a liquid concentration c.
Here c is the fugacity in bar and the loading is in mol/kg.

The quadratic isotherm has the saturation capacity 2 q_s. It is the Langmuir isotherm of capacity q_s for
K1b = 0 and the Langmuir isotherm of capacity 2 q_s for K1b = K1a**2 / 4.

Workflow IAST_explicit_TM fits the quadratic isotherm to one gas and the Langmuir isotherm to the other gas
with a common q_s, and uses eqs 24 and 25.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

IDS = {"IAST_explicit_TM"}
# A fit with a common q_s above this multiple of the largest measured loading does not identify q_s.
LARGEST_CAPACITY = 1e3
# Largest K1b / (K1a**2 / 4) of a fit. The value 1 is a Langmuir isotherm of capacity 2 q_s.
LARGEST_SECOND = 1e4


@dataclass(frozen=True)
class Quadratic:
    """Pure-component isotherm of eq 8: q = q_s (Ka + 2 Kb f) f / (1 + Ka f + Kb f**2), with Ka > 0 and Kb >= 0."""

    capacity: float
    first: float
    second: float

    def __post_init__(self):
        if (not all(math.isfinite(v) for v in (self.capacity, self.first, self.second))
                or self.capacity <= 0 or self.first <= 0 or self.second < 0):
            raise ValueError("The quadratic isotherm requires finite q_s > 0, Ka > 0 and Kb >= 0.")

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity (eq 15)."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        f = math.exp(logf)
        u, v = self.first * f, self.second * f * f
        return (self.capacity * (u + 2. * v) / (1. + u + v),
                self.capacity * (u + 4. * v + u * v) / (1. + u + v) ** 2,
                self.capacity * math.log1p(u + v))

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        u, v = self.first * f, self.second * f * f
        q = self.capacity * (u + 2. * v) / (1. + u + v)
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def explicit_binary(capacity, first, second, affinity, layer, c1, c2):
    """Eqs 22 and 23: gas 1 quadratic (K1a = first, K1b = second), gas 2 BET (K2a = affinity, K2b = layer).

    Returns q_1, q_2 and the pure reference fugacities c0_1 and c0_2 of eq 2.
    """
    if c1 == 0 and c2 == 0:
        return 0., 0., math.nan, math.nan
    free = 1. - layer * c2
    if free <= 0:
        raise ValueError("The fugacity of the gas with the BET isotherm is not below its limit 1 / Kb.")
    weight = first * c1 + affinity * c2
    lead = first * free - second * c1
    root = math.sqrt(lead * lead + 4. * second * weight * free)
    # Eq 22, z_1 / c_1. The second form is the same root without a difference of close numbers for lead < 0.
    ratio = (lead + root) / (2. * weight) if lead >= 0 else 2. * second * free / (root - lead)
    # Eq 21 gives z_2 - K2b c_2 = K2a c_2 ratio**2 / (K1a ratio + K1b). This replaces z_2 = 1 - z_1 (eq 11),
    # which loses digits for a trace of gas 2.
    shared = ratio * ratio / (first * ratio + second)
    z1, z2 = ratio * c1, c2 * (affinity * shared + layer)
    # The two terms of eq 23 after division by c_1 and c_2. They remain finite if one gas is absent.
    inverse = (ratio * c1 * (ratio * ratio + first * ratio + second) / (first * ratio + 2. * second)
               + affinity * c2 * shared * (1. + shared))
    total = capacity / inverse
    return total * z1, total * z2, 1. / ratio, 1. / (affinity * shared + layer)


@dataclass(frozen=True)
class ExplicitBinary:
    """Binary isotherm of eqs 22 and 23 for two gases in the order of the caller.

    quadratic is (Ka, Kb) of the gas with index quadratic_gas. bet is (Ka, Kb) of the other gas, with
    Kb = 0 for a Langmuir isotherm. windows holds the fitted fugacity range of each gas.
    """

    capacity: float
    quadratic: tuple
    bet: tuple
    quadratic_gas: int
    windows: np.ndarray

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        i = self.quadratic_gas
        result = explicit_binary(self.capacity, *self.quadratic, *self.bet, float(f[i]), float(f[1 - i]))
        loading, reference = np.empty(2), np.empty(2)
        loading[[i, 1 - i]], reference[[i, 1 - i]] = result[:2], result[2:]
        outside = np.any((f > 0) & ((reference < self.windows[:, 0] * (1 - 1e-10))
                                    | (reference > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def _data(fugacity, loading):
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    return f, q


def fit_pair(pure):
    """Fit a quadratic and a Langmuir isotherm with a common q_s to the two pure-component isotherms.

    Conventions that the paper does not fix. The paper sets the equal q_s as a constraint of the pure-component fits
    and gives no fit rule. Here one least squares problem holds the absolute loading residuals of both gases
    with equal weight. Both assignments of the quadratic isotherm are fitted and the assignment with the
    smaller sum of squares is used. The first gas has the quadratic isotherm if the two sums are equal.
    Returns q_s, (K1a, K1b), K2a, the index of the gas with the quadratic isotherm and the sum of squares.
    """
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    data = [_data(f, q) for f, q in pure]
    q_scale = max(q.max() for _, q in data)
    best = None
    for gas in (0, 1):
        (f1, q1), (f2, q2) = data[gas], data[1 - gas]
        s1, s2 = f1.max(), f2.max()
        x1, x2, target = f1 / s1, f2 / s2, np.r_[q1, q2] / q_scale

        def shape(v):
            # v = (ln(K1a s1), K1b / (K1a**2 / 4), ln(K2a s2)).
            u, w = math.exp(v[0]) * x1, math.exp(v[2]) * x2
            square = v[1] * u * u / 4.
            return np.r_[(u + 2. * square) / (1. + u + square), w / (1. + w)]

        def capacity(v):
            g = shape(v)
            return float(g @ target / (g @ g))

        def residual(v):
            return capacity(v) * shape(v) - target

        bounds = ([-14., 0., -14.], [14., LARGEST_SECOND, 14.])
        found = None
        for first in (-1., 1., 3.):
            for affinity in (-1., 1., 3.):
                for second in (0.2, 1., 5.):
                    trial = least_squares(residual, [first, second, affinity], bounds=bounds, x_scale="jac",
                                          ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
                    if trial.success and np.isfinite(trial.cost) and (found is None or trial.cost < found.cost):
                        found = trial
                    if found is not None and found.cost < 1e-26:
                        break
                if found is not None and found.cost < 1e-26:
                    break
            if found is not None and found.cost < 1e-26:
                break
        if found is None:
            continue
        scaled = capacity(found.x)
        if not 0 < scaled <= LARGEST_CAPACITY:
            continue
        k1a = math.exp(found.x[0]) / s1
        candidate = (float(scaled * q_scale), (float(k1a), float(found.x[1] * k1a * k1a / 4.)),
                     float(math.exp(found.x[2]) / s2), gas, float(2. * found.cost * q_scale * q_scale))
        if best is None or candidate[4] < best[4]:
            best = candidate
    if best is None:
        raise ValueError("The pure-component isotherms do not identify a common capacity q_s: they are close to linear, "
                         "or the fit did not converge.")
    return best


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature. The flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Tarafder and Mazzotti workflow {workflow!r}.")
    capacity, quadratic, affinity, gas, _ = fit_pair(pure)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return ExplicitBinary(capacity, quadratic, (affinity, 0.), gas, np.asarray(windows))
