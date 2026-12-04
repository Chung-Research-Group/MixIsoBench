"""Mobile adsorbed molecules on a heterogeneous surface of four patches (Nitta, Yamaguchi, Tokunaga, Katayama).

T. Nitta, A. Yamaguchi, N. Tokunaga and T. Katayama, J. Chem. Eng. Japan 24, 312 (1991),
DOI 10.1252/jcej.24.312.

Each patch is a two-dimensional fluid of hard discs (scaled particle theory) with a van der Waals attraction.
eta_i is the reduced surface density of gas i on a patch, eta = sum_i eta_i, beta_i the area of a disc,
u_ij = v_ij / kT the reduced attraction and K_i the adsorption equilibrium constant of the patch.

    Eq. (10), one gas:   ln(K f) = ln eta - ln(1 - eta) + (3 - 2 eta) eta / (1 - eta)**2 - u eta
    Eq. (19), mixture:   ln(K_i f_i) = ln eta_i - ln(1 - eta) + eta / (1 - eta)
                                       + [sum_j (beta_i / beta_j) eta_j] (2 - eta) / (1 - eta)**2 - sum_j u_ij eta_j
    Eq. (22):            d ln(K f) / d eta = 1 / eta + 1 / (1 - eta) + (3 - eta) / (1 - eta)**3 - u
    Eq. (29), Table 1:   <eta_i> = sum_m f(m) eta_i(m), four patches with the same order for each gas
    Eq. (31):            q_i = q_i0 <eta_i> / 0.907
    Eq. (33):            ln K(m) = ln A0 - ln[(1 + gamma t(m)) T / T0] / 2 + (eps0 / kT) (1 + gamma t(m))
    Eq. (36):            u_ij = sqrt(u_i u_j q_j0 / q_i0) (1 - k_ij), and beta_i / beta_j = q_j0 / q_i0

The paper gives the critical point of one patch below Eq. (16): (v / kT)_c = 11.68 at eta_c = 0.2153.

Conventions of this module that the paper does not fix:

* The paper fits q0, A0, eps0 and gamma of each gas to isotherms at several temperatures and to isosteric heats,
  and takes v = 4.8 eps_LJ from the Lennard-Jones depth of the gas. This module has one isotherm of each gas at
  one temperature and no property of the gas. It fits four numbers for each gas to absolute loading residuals:
  q0, K0, w and u = v / kT, with ln K(m) = ln K0 + w t(m). w is sqrt(2) sigma / kT, the width of the energy
  distribution of Eq. (26) in units of kT. The factor (1 + gamma t(m))**(-1/2) of Eq. (33) is set to one in
  the fit, because one isotherm does not separate gamma from w. `patch_log_affinity` gives the complete Eq. (33).
* u is fitted between zero and 0.98 of the critical value, so that each pure patch isotherm has one branch.
* The registered workflow uses k_12 = 0, the predictive mode of the paper. `MobilePatchwise.interaction` is k_12.
* The fugacity f in bar replaces the product of fugacity coefficient and pressure. K is in 1/bar.

Eq. (19) comes from one partition function, so d(ln f_i) / d(q_j) is a symmetric matrix on each patch. The hard
disc terms of Eq. (19) with the mixing rule beta = sum_i x_i beta_i are not stable at each density: for discs of
different area the matrix loses positive definiteness close to eta = 1, at a lower density for a larger ratio of
the areas. The mixture calculation therefore has two parts. It solves Eq. (19) by a damped Newton iteration from
the coverage of each gas alone, and takes this solution if its total coverage is in the range where a grid of
states is locally stable. In the other case it follows the low-density branch of each patch from the Henry limit
and stops with an error at the limit of local stability. It does not make an equal-area construction for a
two-dimensional phase change.
"""
from dataclasses import dataclass
from functools import cache, cached_property
import math

import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import expit

IDS = {"Nitta_mobile"}
# Table 1 of the paper: dividing points t(m) and surface fractions f(m) of the four patches. They are the first
# four positive points of the 16 point Hermite-Gauss formula, with f(m) = 2 weight / sqrt(pi) (Eq. 29).
NODES = np.array([0.2735, 0.8230, 1.3803, 1.9518])
FRACTIONS = np.array([0.573, 0.317, 0.095, 0.015])
# Reduced surface density of close packed discs, as printed with Eq. (31).
PACKING = 0.907
# A pure-component fit stays below this fraction of the critical attraction of one patch.
SUBCRITICAL = 0.98
# A fit at this ratio of q0 to the largest measured loading does not identify q0.
LARGEST_CAPACITY = 100.
# Largest fitted width w of the energy distribution in units of kT.
WIDEST = 12.
# The path from the Henry limit starts at this total coverage of the densest patch.
START_COVERAGE = 1e-3
# Largest change of z = ln[eta_i / (1 - eta)] in one step of the path, at a coverage above DILUTE.
STRIDE = 0.5
DILUTE = 0.02
UNSTABLE = ("The adsorbed phase is unstable at this state: a two-dimensional phase change. "
            "The patch equation gives no single-phase loading.")


def _hard_slope(eta):
    """Eq. (22) without the attraction term."""
    return 1. / eta + 1. / (1. - eta) + (3. - eta) / (1. - eta) ** 3


@cache
def critical_attraction():
    """(v / kT)_c and eta_c of one patch: the least value of Eq. (22) without attraction, and its position."""
    result = minimize_scalar(_hard_slope, bounds=(1e-6, 1. - 1e-6), method="bounded", options={"xatol": 1e-13})
    return float(result.fun), float(result.x)


def patch_log_affinity(log_a0, energy, gamma, temperature_ratio=1.):
    """Eq. (33): ln K(m) of the four patches. energy is eps0 / kT and temperature_ratio is T / T0."""
    ratio = 1. + gamma * NODES
    return log_a0 - .5 * np.log(ratio * temperature_ratio) + energy * ratio


def _patch_coverage(target, attraction):
    """Solve Eq. (10) at target = ln(K f). Return v = ln[eta / (1 - eta)], eta and d(eta) / d(target)."""
    target = np.asarray(target, dtype=float)
    # The right side of Eq. (10) is below v + 0.01 for v < -7 and above v - u for all v. These give a bracket.
    low = np.minimum(target, -2.) - 5.
    high = np.minimum(target + attraction + 1e-9, 36.)
    # Start close above the solution. With D = 1 / (1 - eta) the right side of Eq. (10) is
    # ln(D - 1) + D**2 + D - 2 - u (1 - 1 / D), so that D**2 + D - 2 < target + u if D > 2.
    with np.errstate(over="ignore", divide="ignore"):
        d = np.minimum(1. + np.exp(high), np.maximum(2., .5 * (np.sqrt(9. + 4. * np.maximum(high, 0.)) - 1.)))
        v = np.clip(np.log(d - 1.), low, high)
    tolerance = 2e-14 * np.maximum(1., np.abs(target))
    with np.errstate(over="ignore", invalid="ignore"):
        for _ in range(200):
            eta, hole = expit(v), expit(-v)
            miss = v + (3. - 2. * eta) * eta / hole ** 2 - attraction * eta - target
            done = np.abs(miss) <= tolerance
            if done.all():
                break
            low = np.where(miss < 0, v, low)
            high = np.where(miss < 0, high, v)
            slope = 1. + ((3. - eta) / hole ** 3 - attraction) * eta * hole
            step = v - miss / slope
            # A Newton step that leaves the bracket is replaced by a bisection. A solved element does not move.
            v = np.where(done, v, np.where((step > low) & (step < high), step, .5 * (low + high)))
    eta, hole = expit(v), expit(-v)
    slope = 1. + ((3. - eta) / hole ** 3 - attraction) * eta * hole
    return v, eta, eta * hole / slope


def pure_loading(fugacity, capacity, log_affinity, attraction):
    """Loading (mol/kg) of one gas: Eqs. (10), (29) and (31). log_affinity is ln K(m) of the four patches."""
    f = np.atleast_1d(np.asarray(fugacity, dtype=float))
    loading = np.zeros_like(f)
    positive = f > 0
    target = np.asarray(log_affinity, dtype=float)[None, :] + np.log(f[positive])[:, None]
    loading[positive] = capacity / PACKING * (_patch_coverage(target, attraction)[1] @ FRACTIONS)
    return loading


def fit_pure(fugacity, loading, attraction=None):
    """Fit (q0, ln K0, w, u) of one gas to absolute loading residuals at one temperature. K0 is in 1/bar.

    attraction fixes u = v / kT, for example 4.8 eps_LJ / kT as in the paper. Then the fit has three numbers.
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
    limit = SUBCRITICAL * critical_attraction()[0]
    if attraction is not None and not 0. <= attraction < critical_attraction()[0]:
        raise ValueError("The fixed attraction v / kT must be nonnegative and below the critical value 11.68.")
    free = 3 if attraction is not None else 4
    log_henry = math.log(max((target[target > 0] * f_scale / f[target > 0]).max(), 1e-12))

    memory = {}

    def model(v):
        # The solver asks for the residual and its derivative at the same point: keep the last evaluation.
        key = tuple(v)
        if memory.get("key") != key:
            log_capacity, log_k, width = v[:3]
            strength = v[3] if free == 4 else attraction
            _, eta, slope = _patch_coverage(log_k + width * NODES[None, :] + log_x[:, None], strength)
            scale = math.exp(log_capacity) / PACKING
            value = scale * (eta @ FRACTIONS)
            # d(eta) / d(u) = eta d(eta) / d(ln K) from Eq. (10).
            jac = np.column_stack((value, scale * (slope @ FRACTIONS), scale * ((slope * NODES) @ FRACTIONS),
                                   scale * ((slope * eta) @ FRACTIONS)))
            memory.update(key=key, value=value - target, jac=jac[:, :free])
        return memory

    lower = np.array([math.log(1.0001 * PACKING), log_henry - 60., 0., 0.])[:free]
    upper = np.array([math.log(LARGEST_CAPACITY), log_henry + 25., WIDEST, limit])[:free]
    best = None
    for capacity in (1.2, 3.):
        for width, strength in ((.5, .5 * limit), (3., .05 * limit)):
            # The Henry coefficient of the model is (q0 / 0.907) K0 sum_m f(m) exp(w t(m)).
            log_k = log_henry - math.log(capacity / PACKING) - math.log(FRACTIONS @ np.exp(width * NODES))
            start = np.clip([math.log(capacity), log_k, width, strength][:free], lower, upper)
            result = least_squares(lambda v: model(v)["value"], start, jac=lambda v: model(v)["jac"],
                                   bounds=(lower, upper), x_scale="jac", ftol=1e-14, xtol=1e-14, gtol=1e-14,
                                   max_nfev=400)
            if np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The mobile patch isotherm did not fit the pure-component isotherm.")
    log_capacity, log_k, width = best.x[:3]
    if log_capacity > math.log(LARGEST_CAPACITY) - 1e-3:
        raise ValueError("The pure-component isotherm is too close to a line: it does not identify the capacity q0.")
    strength = best.x[3] if free == 4 else attraction
    return float(math.exp(log_capacity) * q_scale), float(log_k - math.log(f_scale)), float(width), float(strength)


@dataclass(frozen=True)
class MobilePatchwise:
    """Binary mixture on the four patches of Table 1, with the same order of the patches for both gases.

    capacity is q0 (mol/kg) of each gas, log_affinity is ln K(m) with K in 1/bar and shape (2, 4), attraction is
    u = v / kT of each gas, windows holds the fugacity range (bar) of each pure-component isotherm and interaction is k_12.
    """

    capacity: np.ndarray
    log_affinity: np.ndarray
    attraction: np.ndarray
    windows: np.ndarray
    interaction: float = 0.

    def __post_init__(self):
        for name in ("capacity", "log_affinity", "attraction", "windows"):
            object.__setattr__(self, name, np.asarray(getattr(self, name), dtype=float))
        shapes = [np.shape(v) for v in (self.capacity, self.log_affinity, self.attraction, self.windows)]
        if shapes != [(2,), (2, len(NODES)), (2,), (2, 2)]:
            raise ValueError("The mobile patch model needs two gases and one ln K for each of the four patches.")
        if (not all(np.isfinite(v).all() for v in (self.capacity, self.log_affinity, self.attraction))
                or np.any(self.capacity <= 0) or np.any(self.attraction < 0)
                or np.any(self.attraction >= critical_attraction()[0]) or not self.interaction <= 1.):
            raise ValueError("The mobile patch model needs q0 > 0, 0 <= v / kT < 11.68 and k_12 <= 1, all finite.")

    @cached_property
    def _pair(self):
        """beta_i / beta_j = q_j0 / q_i0 and the reduced attraction u_ij of Eq. (36)."""
        ratio = self.capacity[None, :] / self.capacity[:, None]
        cross = np.sqrt(np.outer(self.attraction, self.attraction) * ratio)
        cross[[0, 1], [1, 0]] *= 1. - self.interaction
        return ratio, cross

    def _chemical(self, z):
        """Right side of Eq. (19) at z_i = ln[eta_i / (1 - eta)], for rows of states.

        Return the value, its derivative in z and its derivative in eta. With D = 1 / (1 - eta):
        eta / (1 - eta) = D - 1, (2 - eta) / (1 - eta)**2 = D**2 + D and (3 - eta) / (1 - eta)**3 = 2 D**3 + D**2.
        """
        ratio, cross = self._pair
        weight = np.exp(z)
        d = 1. + weight.sum(axis=1)
        eta = weight / d[:, None]
        packing = d * d + d
        share = eta @ ratio.T
        value = z + (d - 1.)[:, None] + share * packing[:, None] - eta @ cross.T
        in_eta = ((1. + ratio)[None, :, :] * packing[:, None, None]
                  + share[:, :, None] * (2. * d ** 3 + d * d)[:, None, None] - cross[None, :, :])
        in_eta[:, [0, 1], [0, 1]] += 1. / eta
        in_z = (in_eta - np.einsum("mij,mj->mi", in_eta, eta)[:, :, None]) * eta[:, None, :]
        return value, in_z, in_eta

    def _stable(self, in_eta):
        """Local stability of each row: d(ln f_i) / d(q_j) is a symmetric matrix and must be positive definite."""
        hessian = in_eta / self.capacity[None, None, :]
        with np.errstate(invalid="ignore"):
            return (hessian[:, 0, 0] > 0) & (hessian[:, 0, 0] * hessian[:, 1, 1] > hessian[:, 0, 1] * hessian[:, 1, 0])

    @cached_property
    def convex_below(self):
        """Total coverage below which every state of a grid of surface densities is locally stable.

        The grid has 91 total coverages and 97 compositions. Eq. (19) is the gradient of a potential that is
        convex where the states are stable, so a solution with a total coverage below this value is the only
        one in this range, as far as the grid resolves it. The value is one if the whole grid is stable. For
        discs of different area the hard disc terms of Eq. (19) alone lose stability close to eta = 1, so the
        value is below one for most pairs.
        """
        total = expit(np.linspace(-9., 9., 91))
        part = expit(np.linspace(-12., 12., 97))
        eta = np.stack([np.outer(total, part).ravel(), np.outer(total, 1. - part).ravel()], axis=1)
        z = np.log(eta) - np.log1p(-np.repeat(total, part.size))[:, None]
        stable = self._stable(self._chemical(z)[2]).reshape(total.size, part.size).all(axis=1)
        if stable.all():
            return 1.
        first = int(np.argmin(stable))
        return float(total[first - 1]) if first else 0.

    def log_fugacity(self, coverage, patch):
        """ln f_i (bar) of Eq. (19) on one patch at the reduced surface densities eta_i of the two gases."""
        coverage = np.asarray(coverage, dtype=float)
        if coverage.shape != (2,) or np.any(coverage <= 0) or coverage.sum() >= 1.:
            raise ValueError("The two reduced surface densities must be positive and their sum below one.")
        z = (np.log(coverage) - math.log1p(-coverage.sum()))[None, :]
        return self._chemical(z)[0][0] - self.log_affinity[:, patch]

    def _correct(self, z, target):
        """Damped Newton iteration of Eq. (19) in z, for rows of patches. Return None if it does not converge."""
        tolerance = 1e-13 * np.maximum(10., np.abs(target).max(axis=1))
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                value, in_z, in_eta = self._chemical(z)
                miss = target - value
                for _ in range(100):
                    size = np.abs(miss).max(axis=1)
                    if not np.isfinite(size).all():
                        return None
                    if np.all(size <= tolerance):
                        return z, in_eta
                    delta = np.linalg.solve(in_z, miss[:, :, None])[:, :, 0]
                    # The whole step of a patch is shortened, so that it keeps the Newton direction.
                    scale = np.minimum(1., 3. / np.maximum(np.abs(delta).max(axis=1), 1e-300))
                    for _ in range(40):
                        trial = self._chemical(z + scale[:, None] * delta)
                        trial_miss = target - trial[0]
                        # A patch keeps its step if the largest residual falls. A nonfinite residual does not fall.
                        worse = ~(np.abs(trial_miss).max(axis=1) < size) & (size > tolerance)
                        if not worse.any():
                            break
                        scale = np.where(worse, .5 * scale, scale)
                    else:
                        # No shorter step lowers the residual: accept a residual at the rounding level only.
                        return (z, in_eta) if np.all(size <= 1e3 * tolerance) else None
                    z, miss, in_z, in_eta = z + scale[:, None] * delta, trial_miss, trial[1], trial[2]
        except np.linalg.LinAlgError:
            return None
        return None

    def _follow(self, target):
        """Follow the low-density branch of each patch from the Henry limit to target = ln(K_i f_i)."""
        # Both fugacities are multiplied by exp(position). The path starts where the densest patch is dilute.
        position = min(0., math.log(START_COVERAGE) - float(np.logaddexp(target[:, 0], target[:, 1]).max()))
        state = self._correct(target + position, target + position)
        if state is None:
            raise ValueError("The mobile patch equations did not converge at low loading.")
        z, in_eta = state
        step = 1.
        while position < 0.:
            if not self._stable(in_eta).all():
                raise ValueError(UNSTABLE)
            weight = np.exp(z)
            eta = weight / (1. + weight.sum(axis=1))[:, None]
            in_z = (in_eta - np.einsum("mij,mj->mi", in_eta, eta)[:, :, None]) * eta[:, None, :]
            tangent = np.linalg.solve(in_z, np.ones((len(z), 2, 1)))[:, :, 0]
            # Short steps in z where a patch can lose stability. Longer steps while all patches are dilute.
            reach = STRIDE if eta.sum(axis=1).max() > DILUTE else 4. * STRIDE
            step = min(step, reach / np.abs(tangent).max())
            while True:
                size = min(step, -position)
                guess = z + size * tangent
                state = self._correct(guess, target + position + size)
                # A large correction is a jump to another branch of the isotherm. Take a smaller step.
                if state is not None and np.abs(state[0] - guess).max() <= STRIDE:
                    break
                step = .5 * size
                if step < 1e-9:
                    raise ValueError(UNSTABLE)
            (z, in_eta), position = state, position + size
            step = 2. * step
        if not self._stable(in_eta).all():
            raise ValueError(UNSTABLE)
        return z

    def coverage(self, log_f, follow=None):
        """eta_i(m) of both gases on each patch at the log fugacities ln f_i (bar): rows are patches.

        follow=True follows the low-density branch of each patch from the Henry limit. follow=False solves
        Eq. (19) from the coverage of each gas alone and accepts a locally stable solution. The default takes the
        direct solution if it is in the range of `convex_below`, where it is the only one, and follows the path
        in the other case. The path is also followed if the direct iteration does not converge.
        """
        target = self.log_affinity.T + np.asarray(log_f, dtype=float)[None, :]
        state = None
        if not follow:
            start = np.column_stack([_patch_coverage(target[:, i], self.attraction[i])[0] for i in range(2)])
            state = self._correct(start, target)
            if state is not None:
                weight = np.exp(state[0]).sum(axis=1)
                if follow is None and (weight / (1. + weight)).max() > self.convex_below:
                    state = None
                elif not self._stable(state[1]).all():
                    raise ValueError(UNSTABLE)
        z = self._follow(target) if state is None else state[0]
        weight = np.exp(z)
        return weight / (1. + weight.sum(axis=1))[:, None]

    def pure(self, component, fugacity):
        """Loading (mol/kg) of one gas alone at the fugacity in bar."""
        return pure_loading(fugacity, self.capacity[component], self.log_affinity[component],
                            self.attraction[component])

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            loading = self.capacity / PACKING * (FRACTIONS @ self.coverage(np.log(f)))
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = self.pure(i, f[i])[0]
        if not np.isfinite(loading).all():
            raise ValueError("The mobile patch model returned a nonfinite loading.")
        outside = np.any(present & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature and return the mixture model. Binary data are not used."""
    if workflow not in IDS:
        raise ValueError(f"Unknown mobile patch workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_pure(f, q) for f, q in pure]
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return MobilePatchwise(np.array([fit[0] for fit in fits]),
                           np.array([fit[1] + fit[2] * NODES for fit in fits]),
                           np.array([fit[3] for fit in fits]), np.asarray(windows))
