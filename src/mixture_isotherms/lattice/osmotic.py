"""Osmotic theory of adsorption of gas mixtures: a vacancy solution with osmotic coefficients.

Part I: Bering, Serpinskii and Yakubov, Bull. Acad. Sci. USSR Div. Chem. Sci. 26, 659 (1977), DOI 10.1007/BF01108176.
Part II: Yakubov, Bering and Serpinskii, Bull. Acad. Sci. USSR Div. Chem. Sci. 26, 909 (1977), DOI 10.1007/BF01152680.

The adsorbed gases and the vacancies form a solution. The integral of the Gibbs adsorption equation is (part II,
eqs 2 and 7)

    Phi / (R T) = -a_m12 g12 ln(1 - theta),    theta = a1 / a_m1 + a2 / a_m2,

with the limiting adsorption of the mixture 1 / a_m12 = z1 / a_m1 + z2 / a_m2 (eq 4) and the additive osmotic
coefficient g12 = g1 z1 + g2 z2 (eq 5, the case that the paper solves from the pure-component isotherms alone). z_i is the
mole fraction of gas i in the adsorbed mixture, a_i the loading (mol/kg), a_mi the limiting adsorption of pure gas i
and g_i its osmotic coefficient.

Pure gas (part I, eqs 17 and 30; part II, boundary condition 1):

    f = K [a / (a_m - a)]**g

K is the fugacity at half filling (bar). This is the Sips isotherm with the exponent 1 / g.

Mixture (part II, eq 15, equal to eq 14; part I, eqs 33 and 34), with r1 = g12 - z2 dg12/dz2 and
r2 = g12 + z1 dg12/dz2 (part I, eq IV), which are g1 and g2 for eq 5, and h = ln(1 - theta) / theta + 1:

    ln f1 = ln(K1 z1) + r1 ln[theta / (1 - theta)] + z2 a_m12 (r1 / a_m2 - r2 / a_m1) h
            + r1 ln[a_m12 g12 / (a_m1 g1)] + z2**2 (r1 - r2) ln[a_m1 g1 / (a_m2 g2)]
    ln f2 = ln(K2 z2) + r2 ln[theta / (1 - theta)] - z1 a_m12 (r1 / a_m2 - r2 / a_m1) h
            + r2 ln[a_m12 g12 / (a_m2 g2)] + z1**2 (r2 - r1) ln[a_m2 g2 / (a_m1 g1)]

Limits that the paper states: g1 = g2 = 1 and a_m1 = a_m2 is the Langmuir equation of a mixture; a_m1 g1 = a_m2 g2
is an ideal adsorbed solution (Raoult's law at constant Phi, part II, eqs 8 to 10).

The equations satisfy the Gibbs adsorption equation with the Phi above for all parameters. The papers do not discuss
the stability of the adsorbed phase. At zero loading the activity coefficients of eq 15 are ln gamma_1 = A z2**2 and
ln gamma_2 = A z1**2 with A = (g1 - g2) ln[a_m1 g1 / (a_m2 g2)] (derived for this code, not in the papers), so the
equations have more than one solution when the two gases are very different (A > 2 at low loading). Convention of
this code: such a state is an error. The code does not select one of the phases.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import expit

IDS = {"Osmotic_BSY"}
# Bounds of the osmotic coefficient g. They are the bounds of the Sips exponent 1 / g of the package (0.1 to 5).
SMALLEST_G, LARGEST_G = 0.2, 10.
# A fit at this ratio of limiting adsorption to the largest measured loading does not identify the limiting adsorption.
LARGEST_CAPACITY = 100.
# Below this filling the series of h(theta) replaces the difference of two close terms.
SERIES_BELOW = 1e-3
# Search range of logit(theta) and grid of logit(z2) for the mixture solution. The grid is fine where the two gases
# share the adsorbed phase. A loop of the isotherm that is narrower than the grid is not found: the code then returns
# one locally stable solution.
FILLING_RANGE = 4000.
COMPOSITION_GRID = np.concatenate(([-700., -350., -150.], np.linspace(-60., -20.5, 80), np.linspace(-20., 20., 401),
                                   np.linspace(20.5, 60., 80), [150., 350., 700.]))
UNSTABLE = ("The adsorbed phase is unstable at this state: the equations of the osmotic theory have more than one "
            "solution. The model gives no single-phase loading.")


def _excess(t):
    """h = ln(1 - theta) / theta + 1 at theta = expit(t). It is zero at theta = 0 and decreases."""
    theta = expit(t)
    small = theta < SERIES_BELOW
    safe = np.where(small, 1., theta)
    series = -theta * (1. / 2. + theta * (1. / 3. + theta * (1. / 4. + theta * (1. / 5. + theta / 6.))))
    return np.where(small, series, 1. - np.logaddexp(0., t) / safe)


def pure_loading(fugacity, half, capacity, osmotic):
    """Loading of one gas: f = K [a / (a_m - a)]**g, or a = a_m / [1 + (K / f)**(1 / g)]."""
    f = np.asarray(fugacity, dtype=float)
    if not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Fugacity must be finite and nonnegative (bar).")
    with np.errstate(divide="ignore"):
        loading = capacity * expit((np.log(f) - math.log(half)) / osmotic)
    return float(loading) if loading.ndim == 0 else loading


def fit_pure(fugacity, loading):
    """Fit (K, a_m, g) of one gas to absolute loading residuals at one temperature.

    The papers do not say how the three constants of a pure gas are found. Convention of this code: least squares
    on the loadings, each gas alone, g between SMALLEST_G and LARGEST_G.
    """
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

    # At fixed K and g the limiting adsorption enters linearly. It is the least squares value.
    def capacity(v):
        shape = expit((u - v[0]) / v[1])
        return max(float(shape @ target) / float(shape @ shape), 1e-300), shape

    def residual(v):
        scale, shape = capacity(v)
        return scale * shape - target

    bounds = ([-60., SMALLEST_G], [60., LARGEST_G])
    best = None
    for osmotic in (0.5, 1., 2., 4.):
        for log_half in (float(np.median(u)), 0., 3.):
            result = least_squares(residual, [log_half, osmotic], bounds=bounds, x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=600)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The osmotic isotherm did not fit the pure-component data.")
    scale = capacity(best.x)[0]
    if scale > LARGEST_CAPACITY:
        raise ValueError("The pure-component isotherm is too far from saturation: it does not identify the limiting adsorption.")
    return math.exp(best.x[0]) * f_scale, scale * q_scale, float(best.x[1])


@dataclass(frozen=True)
class OsmoticSolution:
    """Rows of parameters are (K in bar, a_m in mol/kg, g). windows are the fugacity ranges of the pure-component data."""

    parameters: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.parameters, dtype=float)
        if p.shape != (2, 3) or not np.isfinite(p).all() or np.any(p <= 0):
            raise ValueError("The osmotic theory requires K > 0, a_m > 0 and g > 0 for both gases, all finite.")

    def _state(self, t, w):
        """ln f1, ln f2 (part II, eq 15) and the total loading at logit(theta) = t and logit(z2) = w."""
        half, capacity, osmotic = np.asarray(self.parameters, dtype=float).T
        z1, z2 = expit(-w), expit(w)
        log_z1, log_z2 = -np.logaddexp(0., w), -np.logaddexp(0., -w)
        limit = 1. / (z1 / capacity[0] + z2 / capacity[1])                    # a_m12, eq 4
        mixed = osmotic[0] * z1 + osmotic[1] * z2                             # g12, eq 5
        r1, r2 = osmotic                                                      # part I, eq IV with eq 5
        cross = limit * (r1 / capacity[1] - r2 / capacity[0]) * _excess(t)
        ratio = math.log(capacity[0] * osmotic[0] / (capacity[1] * osmotic[1]))
        first = (math.log(half[0]) + log_z1 + r1 * t + z2 * cross
                 + r1 * np.log(limit * mixed / (capacity[0] * osmotic[0])) + z2 * z2 * (r1 - r2) * ratio)
        second = (math.log(half[1]) + log_z2 + r2 * t - z1 * cross
                  + r2 * np.log(limit * mixed / (capacity[1] * osmotic[1])) - z1 * z1 * (r2 - r1) * ratio)
        return first, second, limit * expit(t)

    def log_fugacity(self, loading):
        """ln f1 and ln f2 (bar) at positive loadings (mol/kg) below the limiting adsorption."""
        a = np.asarray(loading, dtype=float)
        capacity = np.asarray(self.parameters, dtype=float)[:, 1]
        if a.shape != (2,) or not np.isfinite(a).all() or np.any(a <= 0):
            raise ValueError("Provide two finite, positive loadings in mol/kg.")
        theta = float(a @ (1. / capacity))
        if not theta < 1.:
            raise ValueError("The loading is outside the limiting adsorption of the osmotic theory.")
        first, second, _ = self._state(math.log(theta) - math.log1p(-theta), math.log(a[1]) - math.log(a[0]))
        return np.array([first, second])

    def potential(self, loading):
        """Phi / (R T) in mol/kg (part II, eq 7): the integral of the Gibbs adsorption equation."""
        a = np.asarray(loading, dtype=float)
        _, capacity, osmotic = np.asarray(self.parameters, dtype=float).T
        theta = float(a @ (1. / capacity))
        return -float(a @ osmotic) / theta * math.log1p(-theta)

    def _filling(self, w, target, rounds):
        """logit(theta) that gives ln f1 = target at each logit(z2) = w, by bisection. ln f1 increases with theta."""
        w = np.atleast_1d(np.asarray(w, dtype=float))
        low, high = np.full(w.shape, -FILLING_RANGE), np.full(w.shape, FILLING_RANGE)
        for _ in range(rounds):
            mid = .5 * (low + high)
            above = self._state(mid, w)[0] > target
            high = np.where(above, mid, high)
            low = np.where(above, low, mid)
        return .5 * (low + high)

    def _polish(self, t, w, log_f):
        """Newton iteration on (logit(theta), logit(z2)) from a point near a solution. None if it does not converge."""
        def miss(v):
            first, second, _ = self._state(v[0], v[1])
            return np.array([float(first) - log_f[0], float(second) - log_f[1]])

        x = np.array([t, w])
        value = miss(x)
        tolerance = 1e-13 * max(1., float(np.abs(log_f).max()))
        steps = (np.array([1e-6, 0.]), np.array([0., 1e-6]))
        for _ in range(40):
            if np.abs(value).max() < tolerance:
                return x
            slope = np.column_stack([(miss(x + d) - miss(x - d)) / 2e-6 for d in steps])
            try:
                delta = np.linalg.solve(slope, -value)
            except np.linalg.LinAlgError:
                return None
            for _ in range(30):
                trial = miss(x + delta)
                if np.abs(trial).max() < np.abs(value).max():
                    break
                delta = .5 * delta
            else:
                # The residual is at the rounding level if the step is negligible.
                return x if np.abs(value).max() < 100. * tolerance else None
            x, value = x + delta, trial
        return None

    def _stable(self, t, w):
        """True if the matrix d(ln f_i)/d(a_j) is positive definite at logit(theta) = t and logit(z2) = w.

        The matrix is symmetric by the Gibbs adsorption equation. In the variables (t, w) and with Phi of eq 7 the
        test is g12 D > (1 - theta) z1 z2 B**2. Here D = (s z1 - 1) d(ln f1)/dw + (s z2 + 1) d(ln f2)/dw,
        B = -[ln(1 - theta) / theta] [g12 s + g2 - g1] and s = a_m12 (1 / a_m1 - 1 / a_m2).
        """
        _, capacity, osmotic = np.asarray(self.parameters, dtype=float).T
        z1, z2 = float(expit(-w)), float(expit(w))
        upper, lower = self._state(t, w + 1e-6), self._state(t, w - 1e-6)
        slope = (float(upper[0] - lower[0]) / 2e-6, float(upper[1] - lower[1]) / 2e-6)
        mixed = osmotic[0] * z1 + osmotic[1] * z2
        size = (1. / capacity[0] - 1. / capacity[1]) / (z1 / capacity[0] + z2 / capacity[1])
        # -ln(1 - theta) / theta. It is 1 to rounding at very small filling, where theta can underflow.
        ratio = 1. if t < -40. else float(np.logaddexp(0., t) / expit(t))
        bend = ratio * (mixed * size + osmotic[1] - osmotic[0])
        return bool(mixed * ((size * z1 - 1.) * slope[0] + (size * z2 + 1.) * slope[1])
                    > float(expit(-t)) * z1 * z2 * bend * bend)

    def stable(self, loading):
        """True if the adsorbed phase is locally stable at positive loadings (mol/kg) below the limiting adsorption."""
        a = np.asarray(loading, dtype=float)
        theta = float(a @ (1. / np.asarray(self.parameters, dtype=float)[:, 1]))
        if a.shape != (2,) or np.any(a <= 0) or not theta < 1.:
            raise ValueError("Provide two positive loadings below the limiting adsorption (mol/kg).")
        return self._stable(math.log(theta) - math.log1p(-theta), math.log(a[1]) - math.log(a[0]))

    def _mixture(self, log_f):
        def miss(w, rounds):
            t = self._filling(w, log_f[0], rounds)
            return self._state(t, w)[1] - log_f[1], t

        # Each solution of the two equations is a root of this function of the composition. 44 rounds of bisection
        # give logit(theta) to 1e-9, which is enough to find the changes of sign on the grid.
        value, filling = miss(COMPOSITION_GRID, 44)
        if not np.isfinite(value).all():
            raise ValueError("The equations of the osmotic theory exceed the numerical range at this state.")
        positive = value >= 0.
        crossing = np.flatnonzero(positive[:-1] != positive[1:])
        if len(crossing) > 1:
            raise ValueError(UNSTABLE)
        if len(crossing) == 0:
            raise ValueError("The equations of the osmotic theory did not converge at this state.")
        k = int(crossing[0])
        low, high = COMPOSITION_GRID[k], COMPOSITION_GRID[k + 1]
        weight = value[k] / (value[k] - value[k + 1])
        start = (filling[k] + weight * (filling[k + 1] - filling[k]), low + weight * (high - low))
        solution = self._polish(*start, log_f)
        if solution is None or not low <= solution[1] <= high:
            # Slow and safe: a root finder in the composition with the bisection in the filling.
            w = brentq(lambda v: float(miss(v, 90)[0][0]), low, high, xtol=1e-14, rtol=8.9e-16, maxiter=200)
            solution = (float(self._filling(w, log_f[0], 90)[0]), w)
        t, w = float(solution[0]), float(solution[1])
        if not self._stable(t, w):
            raise ValueError(UNSTABLE)
        total = float(self._state(t, w)[2])
        return np.array([expit(-w) * total, expit(w) * total])

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        windows = np.asarray(self.windows, dtype=float)
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            loading = self._mixture(np.log(f))
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = pure_loading(f[i], *np.asarray(self.parameters, dtype=float)[i])
        outside = np.any(present & ((f < windows[:, 0]) | (f > windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature and return the mixture model."""
    if workflow not in IDS:
        raise ValueError(f"Unknown osmotic theory workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    parameters = np.asarray([fit_pure(f, q) for f, q in pure])
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return OsmoticSolution(parameters, np.asarray(windows))
