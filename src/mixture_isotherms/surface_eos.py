"""Mixture adsorption from a two-dimensional equation of state of a mobile adsorbed phase.

Equation of state (Zhou, Hall, Gasem and Robinson, DOI 10.1021/ie00029a026, with U = W = 0):

    [A pi + alpha w**2] [1 - (beta w)**m] = w R T

w is the total loading (mol/kg), pi the spreading pressure and A the specific area. m = 1 is the
two-dimensional van der Waals equation (Hill-de Boer isotherm), m = 1/3 the ZGR equation.
One-fluid mixing rules: alpha = sum_ij x_i x_j alpha_ij and beta = sum_ij x_i x_j beta_ij with
alpha_ij = (alpha_i + alpha_j) / 2 and beta_ij = sqrt(beta_i beta_j). Binary interaction parameters are zero.

The Helmholtz energy of this equation gives, for each gas,

    ln(k_i f_i) = ln w_i - ln(1 - T**m) / m + [T**m / (1 - T**m)] (2 sum_j x_j beta_ij / beta - 1) - sum_j a_ij w_j

with T = beta w and a_ij = 2 alpha_ij / (A R T). k_i is the Henry coefficient (mol/kg/bar). See docs/models/surface-eos.md.

The mixture calculation follows the low-density branch from the Henry limit and stops at the limit of local
stability. It does not make an equal-area construction for a two-dimensional phase change.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

EXPONENT = {"EOS2D_vdW": 1., "EOS2D_ZGR": 1. / 3.}
# beta_ij from the pure covolumes. The registered workflows use the geometric mean.
COVOLUME_RULES = {
    "geometric": lambda beta: np.sqrt(np.outer(beta, beta)),
    "arithmetic": lambda beta: .5 * (beta[:, None] + beta[None, :]),
}
IDS = set(EXPONENT)
# A pure fit must stay below this fraction of the two-dimensional critical attraction.
SUBCRITICAL = 0.98
# A fit at this ratio of covolume capacity to the largest measured loading does not identify the covolume.
LARGEST_CAPACITY = 100.
# The path from the Henry limit starts at this fraction of the covolume.
START_COVERAGE = 1e-4
# Largest change of ln(loading) in one step of the path at a coverage above DILUTE.
STRIDE = 0.25
DILUTE = 0.01
UNSTABLE = ("The adsorbed phase is unstable at this state: a two-dimensional phase change. "
            "The equation of state gives no single-phase loading.")


def critical_attraction(m):
    """Largest a / beta for which the pure isotherm has no van der Waals loop (27/4 for m = 1)."""
    def stiffness(t):
        z = t ** m
        return (1. / (1. - z) + m * z / (1. - z) ** 2) / t
    return float(minimize_scalar(stiffness, bounds=(1e-9, 1. - 1e-9), method="bounded",
                                 options={"xatol": 1e-12}).fun)


def _pure_log_fugacity(w, log_k, beta, a, m):
    z = (beta * w) ** m
    return np.log(w) - np.log1p(-z) / m + z / (1. - z) + -a * w - log_k


def pure_loading(fugacity, log_k, beta, a, m):
    """Loading of one gas on the single-valued branch, by bisection on the coverage."""
    f = np.atleast_1d(np.asarray(fugacity, dtype=float))
    w = np.zeros_like(f)
    positive = f > 0
    target = np.log(f[positive])
    low, high = np.full(target.shape, -700.), np.full(target.shape, 36.)
    with np.errstate(divide="ignore", invalid="ignore"):
        for _ in range(90):
            mid = .5 * (low + high)
            # The coverage is expit(mid), so that both ends of the interval are open.
            t = 1. / (1. + np.exp(-mid))
            above = ~(_pure_log_fugacity(t / beta, log_k, beta, a, m) <= target)
            high = np.where(above, mid, high)
            low = np.where(above, low, mid)
    w[positive] = 1. / (1. + np.exp(-.5 * (low + high))) / beta
    return w


def fit_pure(fugacity, loading, m):
    """Fit (ln k, beta, a) of one gas to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    f_scale, q_scale = f.max(), q.max()
    x, target = f / f_scale, q / q_scale
    limit = SUBCRITICAL * critical_attraction(m)
    log_henry = math.log(max((target[target > 0] / x[target > 0]).max(), 1e-12))

    def residual(v):
        log_k, log_capacity, strength = v
        beta = math.exp(-log_capacity)
        return pure_loading(x, log_k, beta, strength * beta, m) - target

    bounds = ([log_henry - 6., math.log(1.0001), -60.], [log_henry + 25., math.log(LARGEST_CAPACITY), limit])
    best = None
    for capacity in (1.3, 3.):
        for strength in (-5., 0., .6 * limit):
            start = [log_henry + 1., math.log(capacity), strength]
            result = least_squares(residual, start, bounds=bounds, x_scale="jac",
                                   ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=400)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The two-dimensional equation of state did not fit the pure isotherm.")
    log_k, log_capacity, strength = best.x
    if log_capacity > math.log(LARGEST_CAPACITY) - 1e-3:
        raise ValueError("The pure isotherm is too close to a line: it does not identify the covolume.")
    beta = math.exp(-log_capacity) / q_scale
    return log_k + math.log(q_scale / f_scale), beta, strength * beta


@dataclass(frozen=True)
class SurfaceEOS:
    """Rows of parameters are (ln k with k in mol/kg/bar, beta in kg/mol, a in kg/mol)."""

    parameters: np.ndarray
    windows: np.ndarray
    m: float
    covolume: str = "geometric"

    def log_fugacity(self, w):
        """ln f_i (bar) and the matrix d(ln f_i)/d(w_j) at positive loadings w (mol/kg)."""
        log_k, beta, a = self.parameters.T
        m = self.m
        pair = COVOLUME_RULES[self.covolume](beta)
        total, row = w.sum(), pair @ w
        quadratic = w @ row
        coverage = quadratic / total
        if not 0. < coverage < 1.:
            raise ValueError("The loading is outside the covolume limit of the equation of state.")
        z = coverage ** m
        h = z / (1. - z)
        dh = m * z / (coverage * (1. - z) ** 2)
        share = 2. * row * total / quadratic - 1.
        cross = .5 * (a[:, None] + a[None, :])
        value = np.log(w) - math.log1p(-z) / m + h * share - cross @ w - log_k
        d_share = 2. * (pair * total + row[:, None]) / quadratic - 4. * total * np.outer(row, row) / quadratic ** 2
        slope = (np.diag(1. / w) + h * (share[None, :] / total + d_share)
                 + dh * coverage * np.outer(share, share) / total - cross)
        return value, slope

    def _follow(self, log_f):
        """Follow the low-density branch from the Henry limit to the target log fugacities."""
        log_k, beta, _ = self.parameters.T
        henry = np.exp(log_k + log_f)
        position = math.log(START_COVERAGE / max(START_COVERAGE, float(henry @ beta)))
        position = min(position, 0.)
        u = self._correct(np.log(henry) + position, log_f + position)
        if u is None:
            raise ValueError("The two-dimensional equation of state did not converge at low loading.")
        step = 1.
        while position < 0.:
            w = np.exp(u)
            slope = self.log_fugacity(w)[1]
            if np.linalg.eigvalsh(.5 * (slope + slope.T)).min() <= 0:
                raise ValueError(UNSTABLE)
            tangent = np.linalg.solve(slope * w[None, :], np.ones_like(u))
            # Short steps in ln(loading) where the film can lose stability; longer steps in the dilute film.
            reach = STRIDE if w @ COVOLUME_RULES[self.covolume](beta) @ w / w.sum() > DILUTE else 6. * STRIDE
            step = min(step, reach / np.abs(tangent).max())
            while True:
                size = min(step, -position)
                guess = u + size * tangent
                trial = self._correct(guess, log_f + position + size)
                # A large correction is a jump to another branch of the isotherm. Take a smaller step.
                if trial is not None and np.abs(trial - guess).max() <= STRIDE:
                    break
                step = .5 * size
                if step < 1e-9:
                    raise ValueError(UNSTABLE)
            u, position = trial, position + size
            step = 2. * step
        return np.exp(u)

    def _correct(self, u, target):
        """Damped Newton iteration in ln(loading). Return None if it does not converge."""
        def state(v):
            try:
                value, slope = self.log_fugacity(np.exp(v))
            except (ValueError, FloatingPointError):
                return None
            return target - value, slope * np.exp(v)[None, :]

        current = state(u)
        if current is None:
            return None
        for _ in range(50):
            miss, jac = current
            if np.abs(miss).max() < 1e-12:
                return u
            delta = np.clip(np.linalg.solve(jac, miss), -2., 2.)
            for _ in range(30):
                trial = state(u + delta)
                if trial is not None and np.abs(trial[0]).max() < np.abs(miss).max():
                    break
                delta = .5 * delta
            else:
                return None
            u, current = u + delta, trial
        return None

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            loading = self._follow(np.log(f))
        elif present.any():
            i = int(np.argmax(present))
            log_k, beta, a = self.parameters[i]
            loading[i] = pure_loading(f[i], log_k, beta, a, self.m)[0]
        outside = np.any(present & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature and return the mixture model."""
    if workflow not in IDS:
        raise ValueError(f"Unknown surface equation-of-state workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure isotherms are required.")
    m = EXPONENT[workflow]
    parameters = np.asarray([fit_pure(f, q, m) for f, q in pure])
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return SurfaceEOS(parameters, np.asarray(windows), m)
