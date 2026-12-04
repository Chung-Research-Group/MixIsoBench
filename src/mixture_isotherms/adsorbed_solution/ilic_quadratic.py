"""Explicit binary IAST for two quadratic pure-component isotherms with a common capacity parameter.

Ilić, Flockerzi and Seidel-Morgenstern, J. Chromatogr. A 1217, 2132 (2010), DOI 10.1016/j.chroma.2010.02.006,
eqs 4, 9 to 16 and A1 to A10. The erratum, J. Chromatogr. A 1218, 5730 (2011), DOI 10.1016/j.chroma.2011.06.076,
replaces Fig. 2 only. It changes no equation.

Pure-component isotherm of each gas (eq 4), with a capacity parameter Q* that is the same for both gases (eqs 6 and 9):

    q0_i = Q* (b_i1 + 2 b_i2 c) c / (1 + b_i1 c + b_i2 c**2),   b_i1 > 0, b_i2 >= 0

Its integral of q0/c is Q* ln(1 + b_i1 c + b_i2 c**2) (eq 9). The equal spreading pressure (eq 10) with the
adsorbed fractions z_i = c_i / c0_i (eq 11) is the cubic equation F(z_1) = 0 (eqs 12 to 14):

    F = A z**3 + B z**2 + C z + D
    A = alpha x + y,  B = x (beta x - 2 alpha) - y (1 + gamma y),  C = x (alpha - 2 beta x),  D = beta x**2
    alpha = b_11 / b_21,  beta = b_12 / b_21,  gamma = b_22 / b_21,  x = c_1,  y = c_2

F has three real roots z_I <= 0 < z_II < 1 <= z_III (eq A1). The paper writes z_II with the trigonometric
form of the roots (eqs 15 and A2 to A5). The loadings follow from eq 16: q_i = q_t z_i with
1 / q_t = z_1 / q0_1(c_1 / z_1) + z_2 / q0_2(c_2 / z_2).

The paper is written for liquid concentrations. Here c is the partial fugacity in bar and q is in mol/kg.

The quadratic isotherm saturates at 2 Q*. With b_i2 = 0 it is the Langmuir isotherm of capacity Q*; with
b_i2 = b_i1**2 / 4 it is the Langmuir isotherm of capacity 2 Q* and affinity b_i1 / 2. With b_i1**2 > 4 b_i2
it is the dual-site Langmuir isotherm with two sites of capacity Q*; with b_i1**2 < 4 b_i2 it has an inflection.
The pair b_12 = b_22 = 0 is extended Langmuir. The pair with b_22 = 0 is the quadratic and Langmuir pair of
Tarafder and Mazzotti (workflow IAST_explicit_TM, eqs 24 and 25 of their paper).

Workflow IAST_explicit_IFS fits the quadratic isotherm to both gases with a common Q*.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

from .tarafder_mazzotti import Quadratic

IDS = {"IAST_explicit_IFS"}
# A fit with a common Q* above this multiple of the largest measured loading does not identify Q*.
LARGEST_CAPACITY = 1e3
# Largest b_i2 / (b_i1**2 / 4) of a fit. The value 1 is a Langmuir isotherm of capacity 2 Q*.
LARGEST_SECOND = 1e4


def cubic_coefficients(x, y, first, second):
    """Eqs 12 to 14: A, B, C, D of F(z_1) for gas 1 with (b_11, b_12) = first and gas 2 with (b_21, b_22) = second."""
    (b11, b12), (b21, b22) = first, second
    alpha, beta, gamma = b11 / b21, b12 / b21, b22 / b21
    return (alpha * x + y, x * (beta * x - 2. * alpha) - y * (1. + gamma * y), x * (alpha - 2. * beta * x),
            beta * x * x)


def _roots(a, b, c, d):
    """Eqs A2 to A5: the three real roots of a z**3 + b z**2 + c z + d, as (z_I, z_II, z_III)."""
    centre = -b / (3. * a)                                                      # z_* of eq A2
    value = ((a * centre + b) * centre + c) * centre + d                         # f_* of eq A2
    delta = math.sqrt(max(b * b - 3. * a * c, 0.)) / (3. * a)                    # eq A3
    if delta == 0.:
        return centre, centre, centre
    # Eq A4. Rounding can put the argument of arccos just outside [-1, 1] when two roots are close.
    angle = math.acos(min(1., max(-1., -value / (2. * a * delta ** 3)))) / 3.
    return (centre + 2. * delta * math.cos(angle + 2. * math.pi / 3.),         # eq A5a
            centre + 2. * delta * math.cos(angle + 4. * math.pi / 3.),         # eq A5b, eq 15
            centre + 2. * delta * math.cos(angle))                              # eq A5c


def paper_fraction(x, y, first, second):
    """Eq 15 as printed: z_1 = z_II, the root of F in [0, 1]. Requires x > 0 and y > 0."""
    return _roots(*cubic_coefficients(x, y, first, second))[1]


def _middle_root(a, b, c, d):
    """Root z_II of a cubic with z_I <= 0 < z_II < 1 <= z_III, accurate in relative terms for small z_II.

    The trigonometric form (eq A5b) gives z_II with an absolute error of the order of the rounding error
    divided by the distance between z_I and z_II. For a small z_II (a trace gas 1) this distance is small. The
    largest root z_III stays accurate, so this function removes it from the cubic and solves the remaining
    quadratic z**2 + p z + q, whose coefficients keep the small scales of c and d.
    """
    largest = _roots(a, b, c, d)[2]
    q = -d / (a * largest)
    p = (q - c / a) / largest
    root = math.sqrt(max(p * p - 4. * q, 0.))
    # q <= 0, so the larger root of the quadratic is z_II. Use the form without a difference of close numbers.
    return (root - p) / 2. if p <= 0 else -2. * q / (p + root)


def adsorbed_fractions(x, y, first, second):
    """Adsorbed fractions (z_1, z_2) of eqs 10 to 15 for partial fugacities x, y >= 0.

    Convention of this module (the paper does not treat it): the cubic F of eq 12 is solved for the fraction of
    the gas with the smaller adsorbed fraction. The cubic for z_2 is eq 12 with the two gases exchanged; its
    roots are 1 - z_III, 1 - z_II and 1 - z_I. Both fractions keep their relative accuracy for a trace gas.
    """
    if x == 0 and y == 0:
        return math.nan, math.nan
    if y == 0:
        return 1., 0.
    if x == 0:
        return 0., 1.
    if paper_fraction(x, y, first, second) <= .5:
        z1 = _middle_root(*cubic_coefficients(x, y, first, second))
        return z1, 1. - z1
    z2 = _middle_root(*cubic_coefficients(y, x, second, first))
    return 1. - z2, z2


def explicit_binary(capacity, first, second, x, y):
    """Eqs 15 and 16: loadings q_1, q_2 and the pure reference fugacities c0_1 = x / z_1, c0_2 = y / z_2.

    first = (b_11, b_12) and second = (b_21, b_22). The reference fugacity of an absent gas is NaN.
    """
    if x == 0 and y == 0:
        return 0., 0., math.nan, math.nan
    z = adsorbed_fractions(x, y, first, second)
    inverse, reference = 0., []
    for fraction, c, (b1, b2) in zip(z, (x, y), (first, second)):
        if fraction == 0:
            reference.append(math.nan)
            continue
        c0 = c / fraction                                                       # eq 16b
        reference.append(c0)
        # z_i / q0_i(c0_i) of eq 16a, with q0_i of eq 4.
        inverse += fraction * (1. + b1 * c0 + b2 * c0 * c0) / (capacity * (b1 + 2. * b2 * c0) * c0)
    total = 1. / inverse
    return total * z[0], total * z[1], reference[0], reference[1]


@dataclass(frozen=True)
class ExplicitQuadratic:
    """Binary isotherm of eqs 15 and 16. quadratics holds (b_i1, b_i2) of each gas; windows the fitted ranges."""

    capacity: float
    quadratics: tuple
    windows: np.ndarray

    def __post_init__(self):
        values = [self.capacity, *self.quadratics[0], *self.quadratics[1]]
        if (len(self.quadratics) != 2 or not all(math.isfinite(v) for v in values) or self.capacity <= 0
                or self.quadratics[0][0] <= 0 or self.quadratics[1][0] <= 0
                or self.quadratics[0][1] < 0 or self.quadratics[1][1] < 0):
            raise ValueError("The quadratic pair requires finite Q* > 0, b_i1 > 0 and b_i2 >= 0.")

    def pure(self):
        """The two pure-component isotherms as objects for _solution.IASTModel."""
        return [Quadratic(self.capacity, *pair) for pair in self.quadratics]

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        q1, q2, c01, c02 = explicit_binary(self.capacity, *self.quadratics, float(f[0]), float(f[1]))
        reference = np.array([c01, c02])
        outside = bool(np.any((f > 0) & ((reference < self.windows[:, 0] * (1 - 1e-10))
                                         | (reference > self.windows[:, 1] * (1 + 1e-10)))))
        return float(q1), float(q2), outside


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
    """Fit the quadratic isotherm of eq 4 to both pure gases with a common Q*.

    Conventions that the paper does not fix. The paper takes the common Q* (eq 6) as a condition of the pure
    fits and gives no fit rule. Here one least squares problem holds the absolute loading residuals of both
    gases with equal weight. Q* enters linearly and is eliminated. b_i1 > 0 and b_i2 >= 0 (eq 14).
    Returns Q*, ((b_11, b_12), (b_21, b_22)) and the sum of squares.
    """
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    (f1, q1), (f2, q2) = [_data(f, q) for f, q in pure]
    q_scale = max(q1.max(), q2.max())
    s1, s2 = f1.max(), f2.max()
    x1, x2, target = f1 / s1, f2 / s2, np.r_[q1, q2] / q_scale

    def shape(v):
        # v = (ln(b_11 s1), b_12 / (b_11**2 / 4), ln(b_21 s2), b_22 / (b_21**2 / 4)).
        u1, u2 = math.exp(v[0]) * x1, math.exp(v[2]) * x2
        w1, w2 = v[1] * u1 * u1 / 4., v[3] * u2 * u2 / 4.
        return np.r_[(u1 + 2. * w1) / (1. + u1 + w1), (u2 + 2. * w2) / (1. + u2 + w2)]

    def capacity(v):
        g = shape(v)
        return float(g @ target / (g @ g))

    def residual(v):
        return capacity(v) * shape(v) - target

    bounds = ([-14., 0., -14., 0.], [14., LARGEST_SECOND, 14., LARGEST_SECOND])
    found = None
    for second in (0.3, 3.):
        for first in (-1., 1., 3.):
            for other in (-1., 1., 3.):
                for other_second in (0.3, 3.):
                    trial = least_squares(residual, [first, second, other, other_second], bounds=bounds,
                                          x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
                    if trial.success and np.isfinite(trial.cost) and (found is None or trial.cost < found.cost):
                        found = trial
    if found is None:
        raise ValueError("The quadratic pure-component fits with a common Q* did not converge.")
    scaled = capacity(found.x)
    if not 0 < scaled <= LARGEST_CAPACITY:
        raise ValueError("The pure-component isotherms do not identify a common capacity Q*: they are close to linear.")
    b11, b21 = math.exp(found.x[0]) / s1, math.exp(found.x[2]) / s2
    pairs = ((float(b11), float(found.x[1] * b11 * b11 / 4.)), (float(b21), float(found.x[3] * b21 * b21 / 4.)))
    return float(scaled * q_scale), pairs, float(2. * found.cost * q_scale * q_scale)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature. The flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Ilić workflow {workflow!r}.")
    capacity, pairs, _ = fit_pair(pure)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return ExplicitQuadratic(capacity, pairs, np.asarray(windows))
