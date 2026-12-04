"""Explicit ideal adsorbed solution from a Pade form of the pure spreading-pressure relation.

Frey and Rodrigues, AIChE J. 40, 182 (1994), DOI 10.1002/aic.690400121.

The paper writes the pure reference pressure of gas i as a ratio of a first-order and a second-order
polynomial of the reduced spreading pressure Pi (mol/kg), eq 7:

    P0_i = Pi / (a_i + f_i Pi + c_i Pi**2)

With eq 4 of the paper, sum_i P_i / P0_i(Pi) = 1, the mixture spreading pressure is the root of a quadratic
equation, eq 8:

    0 = Pi**2 sum_i c_i P_i + Pi (sum_i f_i P_i - 1) + sum_i a_i P_i

The paper selects the root that gives the Henry constants of the pure-component isotherms at low pressure. The
loadings follow from the Gibbs adsorption equation, eq 6: q_i = P_i dPi/dP_i.

Eq 7 is exact for the pure-component isotherm of eq 9:

    q0 = [(1 - f P) / S - 1] / (2 c P),   S = sqrt((f**2 - 4 a c) P**2 - 2 f P + 1)

Workflow IAST_explicit_FR fits eq 9 to each pure-component isotherm and uses eqs 8 and 6. It is the ideal adsorbed
solution of two isotherms of eq 9 without iteration.

Workflow IAST_L_Pade_FR fits the Langmuir isotherm (eq 10) to each pure-component isotherm and uses the Pade
approximation of the Langmuir reference pressure (eq 18): a = q_m b, f = -b / 2, c = b / (12 q_m). Then eq 8 is
eq 19 of the paper. The loadings follow from eqs 1 and 3 with the Langmuir pure-component loadings at P0_i of eq 18.
This route gives the column "1/2 Pade Approx." of Table 1 of the paper (1.446 and 0.901 mol/kg). It is an
approximation of IAST with Langmuir isotherms. It is not in the registry of workflows, because IAST_L gives the
exact solution and eq 8 has no real root at some states. Call train with this name to use it.

Fugacity is in bar and loading in mol/kg. The paper uses pressure in atm. The equations do not depend on the unit.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

from ..core.models import fit_pure

IDS = {"IAST_explicit_FR"}
# The Pade approximation of IAST with Langmuir isotherms. It is not a registered workflow.
APPROXIMATION = "IAST_L_Pade_FR"
# The isotherm of eq 9 increases up to its limit pressure only if f / sqrt(a c) is above -10 / (3 sqrt 3).
# The paper does not give this bound. It follows from d q0 / d Pi > 0 for Pi below sqrt(a / c).
MONOTONE = -10. / (3. * math.sqrt(3.))
# Largest f / sqrt(a c) of a pure-component fit. A positive value gives an isotherm that is convex from the origin.
LARGEST_RATIO = 50.
# A pure-component fit keeps the largest measured fugacity below this fraction of the limit pressure of eq 9.
LARGEST_FRACTION = 0.999


@dataclass(frozen=True)
class PadeIsotherm:
    """Pure-component isotherm of eq 9 with the constants of eq 7.

    henry is a (mol/kg/bar), linear is f (1/bar) and quadratic is c (kg/mol/bar). The isotherm is real and
    increasing below the limit fugacity 1 / (f + 2 sqrt(a c)). The loading has no upper limit there and
    the reduced spreading pressure reaches sqrt(a / c).
    """

    henry: float
    linear: float
    quadratic: float

    def __post_init__(self):
        a, f, c = self.henry, self.linear, self.quadratic
        if not all(math.isfinite(v) for v in (a, f, c)) or a <= 0 or c <= 0:
            raise ValueError("The isotherm of eq 9 requires finite constants with a > 0 and c > 0.")
        if f <= MONOTONE * math.sqrt(a * c):
            raise ValueError("The isotherm of eq 9 does not increase: f / sqrt(a c) must be above -10 / (3 sqrt 3).")

    @classmethod
    def from_langmuir(cls, capacity, affinity):
        """Pade approximation of the Langmuir reference pressure, eq 18 of the paper."""
        return cls(capacity * affinity, -affinity / 2., affinity / (12. * capacity))

    @property
    def limit_fugacity(self):
        return 1. / (self.linear + 2. * math.sqrt(self.henry * self.quadratic))

    @property
    def limit_potential(self):
        return math.sqrt(self.henry / self.quadratic)

    def _root(self, fugacity):
        a, f, c = self.henry, self.linear, self.quadratic
        square = (f * f - 4. * a * c) * fugacity * fugacity - 2. * f * fugacity + 1.
        if np.any(square <= 0) or np.any(fugacity >= self.limit_fugacity):
            raise ValueError("The fugacity is not below the limit of the isotherm of eq 9, 1 / (f + 2 sqrt(a c)).")
        return np.sqrt(square)

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        p = math.exp(logf)
        root = float(self._root(p))
        lead = 1. - self.linear * p
        # Root of c P Pi**2 - (1 - f P) Pi + a P = 0 with the limit Pi = a P. The loading of eq 9 is Pi / S.
        potential = 2. * self.henry * p / (lead + root)
        loading = potential / root
        return loading, loading * (root + lead - root * root) / (root * root), potential

    def loading(self, fugacity):
        p = np.asarray(fugacity, dtype=float)
        if not np.isfinite(p).all() or np.any(p < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        root = self._root(p)
        q = 2. * self.henry * p / (root * (1. - self.linear * p + root))
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.

    def reference_fugacity(self, potential):
        """Eq 7. The pure-component isotherm has this state only for a potential below sqrt(a / c)."""
        return potential / (self.henry + self.linear * potential + self.quadratic * potential * potential)


def fit_pade(fugacity, loading):
    """Fit eq 9 to one pure-component isotherm with absolute loading residuals at one temperature.

    Conventions that the paper does not fix. The fit variables are f / sqrt(a c) and the ratio of the largest
    measured fugacity to the limit fugacity. The Henry constant is the linear least squares solution at each
    trial. The paper fitted the Henry's law region first and the other constants afterwards.
    """
    p, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (p.ndim != 1 or p.shape != q.shape or not np.isfinite(p).all() or not np.isfinite(q).all()
            or np.any(p < 0) or np.any(q < 0) or np.any(q[p == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = p > 0
    p, q = p[keep], q[keep]
    if len(np.unique(p)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    p_scale, q_scale = p.max(), q.max()
    x, target = p / p_scale, q / q_scale

    def shape(v):
        """Scaled loading of eq 9 for a unit Henry constant."""
        ratio, fraction = v
        s = fraction / (ratio + 2.)
        root = np.sqrt((1. - fraction * x) * (1. - (ratio - 2.) * s * x))
        return 2. * x / (root * (1. - ratio * s * x + root))

    def henry(v):
        g = shape(v)
        return float(g @ target / (g @ g))

    def residual(v):
        return henry(v) * shape(v) - target

    bounds = ([MONOTONE * (1. - 1e-9), 1e-12], [LARGEST_RATIO, LARGEST_FRACTION])
    best = None
    # -sqrt(3) is the ratio of the Pade approximation of a Langmuir isotherm (eq 18).
    for ratio in (-math.sqrt(3.), -1., 0., 2.):
        for fraction in (0.05, 0.3, 0.7, 0.95):
            trial = least_squares(residual, [ratio, fraction], bounds=bounds, x_scale="jac",
                                  ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
            if trial.success and np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
                best = trial
        if best is not None and best.cost < 1e-26:
            break
    if best is None:
        raise ValueError("The fit of eq 9 did not converge.")
    ratio, fraction = best.x
    a = henry(best.x) * q_scale / p_scale
    s = fraction / ((ratio + 2.) * p_scale)
    return PadeIsotherm(float(a), float(ratio * s), float(s * s / a))


@dataclass(frozen=True)
class ExplicitIAS:
    """Mixture of two gases from eq 8.

    isotherms holds the constants of eq 7 of both gases and windows the fitted fugacity range of each gas.
    langmuir is None for eqs 8 and 6 with the isotherm of eq 9. If it holds the Langmuir constants
    (q_m, b) of both gases, the loadings follow from eqs 1 and 3 with the Langmuir pure-component loadings (Table 1 route).
    """

    isotherms: tuple
    windows: np.ndarray
    langmuir: np.ndarray = None

    def potential(self, partial_f_bar):
        """Reduced spreading pressure of eq 8 and the square root of its discriminant."""
        p = np.asarray(partial_f_bar, dtype=float)
        if p.shape != (2,) or not np.isfinite(p).all() or np.any(p < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        a, f, c = (np.array([getattr(gas, name) for gas in self.isotherms])
                   for name in ("henry", "linear", "quadratic"))
        lead = 1. - f @ p
        discriminant = lead * lead - 4. * (a @ p) * (c @ p)
        if lead <= 0 or discriminant <= 0:
            raise ValueError("Eq 8 has no real spreading pressure at this state. "
                             "The state is above the limit of the Pade form of eq 7.")
        root = math.sqrt(discriminant)
        # The root of eq 8 with the limit sum(a_i P_i) at low pressure, written without a difference.
        potential = 2. * (a @ p) / (lead + root)
        for i, gas in enumerate(self.isotherms):
            if p[i] > 0 and potential >= gas.limit_potential:
                raise ValueError(f"The spreading pressure is above the range of the pure-component isotherm of gas {i + 1}. "
                                 "Eq 7 has no pure reference state there.")
        return potential, root

    def __call__(self, partial_f_bar):
        p = np.asarray(partial_f_bar, dtype=float)
        potential, root = self.potential(p)
        if potential == 0:
            return 0., 0., False
        a, f, c = (np.array([getattr(gas, name) for gas in self.isotherms])
                   for name in ("henry", "linear", "quadratic"))
        inverse = a + f * potential + c * potential * potential   # Pi / P0_i of eq 7
        reference = potential / inverse
        if self.langmuir is None:
            # Eq 6 with the derivative of eq 8: dPi/dP_i = (a_i + f_i Pi + c_i Pi**2) / sqrt(discriminant).
            loading = p * inverse / root
        else:
            capacity, affinity = self.langmuir.T
            fraction = p / reference                                           # eq 1
            pure = capacity * affinity * reference / (1. + affinity * reference)   # eq 10
            loading = fraction / np.sum(fraction / pure)                       # eq 3
        outside = np.any((p > 0) & ((reference < self.windows[:, 0] * (1 - 1e-10))
                                    | (reference > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature. The flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS and workflow != APPROXIMATION:
        raise ValueError(f"Unknown Frey and Rodrigues workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    windows = []
    for p, _ in pure:
        p = np.asarray(p, dtype=float)
        if p.ndim != 1 or len(np.unique(p[p > 0])) < 4:
            raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
        windows.append((p[p > 0].min(), p.max()))
    windows = np.asarray(windows)
    if workflow == "IAST_explicit_FR":
        return ExplicitIAS(tuple(fit_pade(p, q) for p, q in pure), windows)
    # Convention that the paper does not fix: independent Langmuir fits of the package (absolute loading residuals).
    try:
        langmuir = np.asarray([fit_pure("langmuir", p, q).parameters for p, q in pure])
    except RuntimeError as error:
        raise ValueError(str(error)) from error
    return ExplicitIAS(tuple(PadeIsotherm.from_langmuir(*row) for row in langmuir), windows, langmuir)
