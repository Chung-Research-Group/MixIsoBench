"""Mixtures of molecules of different size: scaled-particle isotherm and IAS with the modified Langmuir isotherm.

Franses, Siddiqui, Ahn, Chang and Wang, Langmuir 11, 3177 (1995), DOI 10.1021/la00008a050.

The paper treats two solutes that adsorb from a dilute solution at a fluid interface (surface tension data).
Its equations use the bulk concentration c_i and the surface density Gamma_i. This module uses the same
equations for a gas on a solid: the fugacity f_i (bar) replaces c_i and the loading q_i (mol/kg) replaces Gamma_i.

Pure-component isotherm, the modified Langmuir isotherm of the paper (eqs 40 and 41), with theta = q / q_m and
t = theta / (1 - theta):

    K f = t exp(3 t + t**2)                 Pi / (R T) = q_m theta / (1 - theta)**2 = q_m t (1 + t)

It is the isotherm of a film of hard discs in the scaled-particle theory. K q_m is the Henry coefficient.

Workflow Franses_SPT: the scaled-particle isotherm of a mixture of hard discs, eqs 12 to 17 of the paper
(the paper takes it from Talbot, Jin and Wang, Langmuir 10, 1663 (1994)). With v = 1 - theta_1 - theta_2 and
s_ij = sigma_i / sigma_j:

    K_i f_i = theta_i exp(A_i) / v                                                        (eqs 13 and 14)
    A_i = sum_j s_ij (s_ij + 2) theta_j / v + (sum_j s_ij theta_j)**2 / v**2              (eqs 15 and 16)
    q_m1 / q_m2 = (sigma_2 / sigma_1)**2                                                  (eq 17)

Workflow Franses_MLIAS: the ideal adsorbed solution with the modified Langmuir isotherm, eqs 24 to 26, 29
and 42 to 47 of the paper. t_i is the pure state of gas i at the spreading pressure of the mixture:

    t_2 = {[1 + 4 (q_m1 / q_m2) t_1 (1 + t_1)]**(1/2) - 1} / 2                            (eq 46)
    sum_i K_i f_i / [t_i exp(3 t_i + t_i**2)] = 1                                         (eq 47)

Each term of eq 47 is the adsorbed mole fraction x_i (eq 26). The total loading is 1 / q_t = sum_i x_i / q_i0
with q_i0 = q_mi t_i / (1 + t_i) (eq 29). The result is equal to IAST with the same pure-component isotherms.

The paper states that the two models give almost the same loadings. They are equal if q_m1 = q_m2.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq, least_squares

IDS = {"Franses_SPT", "Franses_MLIAS"}
# A fit at this ratio of capacity to the largest measured loading does not identify the capacity:
# the isotherm then differs from a line by 1 % at the largest loading (K f = theta (1 + 4 theta) at low coverage).
LARGEST_CAPACITY = 400.


def _log_t(y):
    """Solve ln t + 3 t + t**2 = y for ln t (eq 40 with y = ln(K f))."""
    y = np.asarray(y, dtype=float)
    # The function is convex and increasing in ln t. Newton steps from a point above the root do not cross it.
    w = np.where(y < 0., y, np.where(y < 1., 0., .5 * np.log(np.maximum(y, 1.))))
    for _ in range(60):
        t = np.exp(w)
        step = (w + t * (3. + t) - y) / (1. + t * (3. + 2. * t))
        w = w - step
        if np.all(np.abs(step) <= 4e-16 * np.maximum(1., np.abs(w))):
            break
    return w


@dataclass(frozen=True)
class ModifiedLangmuir:
    """Eq 40: K f = t exp(3 t + t**2), t = theta / (1 - theta), q = q_m theta.

    log_affinity is ln K with K in 1/bar. capacity is q_m in mol/kg.
    """

    log_affinity: float
    capacity: float

    def __post_init__(self):
        if not (math.isfinite(self.log_affinity) and math.isfinite(self.capacity)) or self.capacity <= 0:
            raise ValueError("The modified Langmuir isotherm requires a finite ln K and a finite q_m > 0.")

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and Pi / (R T) (eq 41) at ln f. The form that IASTModel reads."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        t = math.exp(float(_log_t(logf + self.log_affinity)))
        return (self.capacity * t / (1. + t), self.capacity * t / ((1. + t) ** 3 * (1. + 2. * t)),
                self.capacity * t * (1. + t))

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        q = np.zeros_like(f)
        positive = f > 0
        t = np.exp(_log_t(np.log(f[positive]) + self.log_affinity))
        q[positive] = self.capacity * t / (1. + t)
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_pure(fugacity, loading):
    """Fit (K, q_m) of eq 40 to absolute loading residuals at one temperature.

    The paper gives no fit rule for gas data. This is the rule of the package.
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
    log_x, target = np.log(f / f_scale), q / q_scale
    log_henry = math.log(max((target[target > 0] / np.exp(log_x[target > 0])).max(), 1e-12))

    def residual(v):
        # v is (ln of the Henry coefficient, ln q_m), in the scaled units.
        t = np.exp(_log_t(log_x + v[0] - v[1]))
        return math.exp(v[1]) * t / (1. + t) - target

    bounds = ([log_henry - 6., math.log(1.0001)], [log_henry + 30., math.log(LARGEST_CAPACITY)])
    best = None
    for capacity in (1.2, 2., 5.):
        for shift in (0.5, 3., 8.):
            result = least_squares(residual, [log_henry + shift, math.log(capacity)], bounds=bounds, x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=400)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The modified Langmuir isotherm did not fit the pure-component isotherm.")
    log_k, log_capacity = best.x
    if log_capacity > math.log(LARGEST_CAPACITY) - 1e-3:
        raise ValueError("The pure-component isotherm is too close to a line: it does not identify the capacity.")
    return ModifiedLangmuir(float(log_k - log_capacity - math.log(f_scale)), float(math.exp(log_capacity) * q_scale))


def _windows(pure):
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return np.asarray(windows)


def _fugacities(partial_f_bar):
    f = np.asarray(partial_f_bar, dtype=float)
    if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Provide two finite, nonnegative fugacities in bar.")
    return f


@dataclass(frozen=True)
class ModifiedLangmuirIAS:
    """Workflow Franses_MLIAS: eqs 42 to 47 with eqs 26 and 29."""

    pure: tuple
    windows: np.ndarray

    def state(self, partial_f_bar):
        """Loadings, adsorbed mole fractions, pure reference fugacities and t_i of a state with two gases."""
        f = _fugacities(partial_f_bar)
        if np.any(f <= 0):
            raise ValueError("The mixture state requires two positive fugacities.")
        first, second = self.pure
        ratio = first.capacity / second.capacity
        log_activity = np.log(f) + np.array([first.log_affinity, second.log_affinity])

        def reference(z):
            t1 = math.exp(z)
            s = 4. * ratio * t1 * (1. + t1)
            # Eq 46, in a form that keeps the precision at low coverage: [(1 + s)**0.5 - 1] / 2.
            return np.array([t1, .5 * s / (math.sqrt(1. + s) + 1.)])

        def log_fraction(z):
            t = reference(z)
            return log_activity - np.log(t) - t * (3. + t), t

        def closure(z):
            return float(np.logaddexp.reduce(log_fraction(z)[0]))                    # ln of the sum of eq 47

        # x_1 <= 1 gives the lower end. x_1 <= 1/2 and x_2 <= 1/2 give the upper end.
        low = float(_log_t(log_activity[0]))
        t2 = math.exp(float(_log_t(log_activity[1] + math.log(2.))))
        s = 4. * t2 * (1. + t2) / ratio
        high = max(float(_log_t(log_activity[0] + math.log(2.))), math.log(.5 * s / (math.sqrt(1. + s) + 1.)))
        while closure(high) > 0.:
            high += .1                                                               # a rounding error at the end
        z = low if closure(low) <= 0. else brentq(closure, low, high, xtol=1e-15, rtol=1e-15, maxiter=200)
        log_x, t = log_fraction(z)
        x = np.exp(log_x)
        x = x / x.sum()
        capacity = np.array([first.capacity, second.capacity])
        total = 1. / np.sum(x * (1. + t) / (capacity * t))                           # eq 29
        with np.errstate(over="ignore"):
            reference_f = np.exp(np.log(f) - log_x)                                  # eq 26
        # The log of the loading stays finite if the loading of one gas is below the smallest double.
        return {"loading": x * total, "x": x, "reference_fugacity": reference_f, "t": t,
                "log_loading": log_x + math.log(total)}

    def __call__(self, partial_f_bar):
        f = _fugacities(partial_f_bar)
        loading, reference_f = np.zeros(2), f.copy()
        present = f > 0
        if present.all():
            state = self.state(f)
            loading, reference_f = state["loading"], state["reference_fugacity"]
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = self.pure[i].loading(f[i])
        # As for the other IAST workflows: the flag reports a pure reference fugacity outside the pure-component data.
        outside = any(p and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                      for p, v, (lo, hi) in zip(present, reference_f, self.windows))
        return float(loading[0]), float(loading[1]), bool(outside)


@dataclass(frozen=True)
class ScaledParticleMixture:
    """Workflow Franses_SPT: eqs 12 to 17."""

    pure: tuple
    windows: np.ndarray

    def _sizes(self):
        capacity = np.array([p.capacity for p in self.pure])
        # Eq 17: the capacity is proportional to 1 / sigma**2. s_ij = sigma_i / sigma_j.
        sigma = 1. / np.sqrt(capacity)
        return capacity, sigma[:, None] / sigma[None, :]

    def log_fugacity(self, loading):
        """ln f_i (bar) and the matrix d(ln f_i)/d(q_j) at positive loadings (mol/kg), eqs 13 to 16."""
        loading = np.asarray(loading, dtype=float)
        if loading.shape != (2,):
            raise ValueError("Provide two loadings in mol/kg.")
        capacity, s = self._sizes()
        theta = loading / capacity
        if not np.all(theta > 0) or not theta.sum() < 1.:
            raise ValueError("The loading is outside the coverage limit of the scaled-particle isotherm.")
        value, slope = self._equations(np.log(theta), s)
        log_k = np.array([p.log_affinity for p in self.pure])
        return value - log_k, slope / loading[None, :]

    @staticmethod
    def _equations(u, s):
        """ln(K_i f_i) and its derivatives with respect to u_j = ln(theta_j). Return None outside the limit."""
        with np.errstate(over="ignore", under="ignore"):
            theta = np.exp(u)
        free = 1. - theta.sum()
        if not free > 0.:
            return None
        linear = (s * (s + 2.)) @ theta
        mean = s @ theta
        with np.errstate(over="ignore", invalid="ignore"):
            value = u - math.log(free) + linear / free + (mean / free) ** 2
            slope = np.eye(2) + theta[None, :] * (
                1. / free + s * (s + 2.) / free + linear[:, None] / free ** 2
                + 2. * mean[:, None] * s / free ** 2 + 2. * (mean ** 2)[:, None] / free ** 3)
        if not (np.isfinite(value).all() and np.isfinite(slope).all()):
            return None
        return value, slope

    def _solve(self, log_activity, u):
        """Damped Newton iteration in u = ln(theta) from a start inside the coverage limit."""
        _, s = self._sizes()

        def state(v):
            out = self._equations(v, s)
            return None if out is None else (out[0] - log_activity, out[1])

        current = state(u)
        if current is None:
            raise ValueError("The scaled-particle isotherm has no start inside the coverage limit.")
        for _ in range(200):
            miss, jac = current
            scale = np.maximum(1., np.abs(log_activity))
            if np.all(np.abs(miss) <= 1e-13 * scale):
                return np.exp(u)
            try:
                delta = np.clip(np.linalg.solve(jac, -miss), -3., 3.)
            except np.linalg.LinAlgError:
                break
            for _ in range(60):
                trial = state(u + delta)
                if trial is not None and np.abs(trial[0] / scale).max() < np.abs(miss / scale).max():
                    break
                delta = .5 * delta
            else:
                # No smaller residual: the iteration is at the limit of the arithmetic.
                if np.all(np.abs(miss) <= 1e-9 * scale):
                    return np.exp(u)
                break
            u, current = u + delta, trial
        raise ValueError("The scaled-particle isotherm did not converge at this state.")

    def __call__(self, partial_f_bar):
        f = _fugacities(partial_f_bar)
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            capacity = np.array([p.capacity for p in self.pure])
            log_activity = np.log(f) + np.array([p.log_affinity for p in self.pure])
            # The start is the ideal adsorbed solution of the same pure-component isotherms. It is inside the coverage limit.
            start = ModifiedLangmuirIAS(self.pure, self.windows).state(f)["log_loading"] - np.log(capacity)
            loading = capacity * self._solve(log_activity, start)
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = self.pure[i].loading(f[i])
        # As for the other equations of state: the flag reports a partial fugacity outside the pure-component data.
        outside = np.any(present & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


MODELS = {"Franses_SPT": ScaledParticleMixture, "Franses_MLIAS": ModifiedLangmuirIAS}


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature and return the mixture model."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Franses workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fitted = tuple(fit_pure(f, q) for f, q in pure)
    return MODELS[workflow](fitted, _windows(pure))
