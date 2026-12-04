"""Multisite Langmuir mixture with Bragg-Williams interactions; the unlike interaction from binary data.

Martinez and Basmadjian, Chem. Eng. Sci. 51, 1043 (1996), DOI 10.1016/0009-2509(95)00350-9, eqs 7, 8 and 12
to 14, the reduced (Flory) form of Table 3 with m_i = s_i = 1.

Each molecule of gas i occupies r_i sites; theta_i = r_i N_i / M is the fraction of sites that gas i covers,
Theta = theta_1 + theta_2 (Table 1). For two gases (eq 12):

    f_1 = M_1 theta_1 / (1 - Theta)**r_1 exp(r_1 W_11 theta_1 / kT + r_1 W_12 theta_2 / kT)
    f_2 = M_2 theta_2 / (1 - Theta)**r_2 exp(r_2 W_22 theta_2 / kT + r_2 W_12 theta_1 / kT)

The loading is q_i = n_s theta_i / r_i, with the site capacity n_s = r_i n_i_inf the same for all gases (eq 7).
With W = 0 this is eq 6, the multisite Langmuir equation of Nitta et al. (workflow multisite_Langmuir). The
pure-component isotherm (eq 8 with one gas) is f = M theta / (1 - theta)**r exp(w theta) with w = r W_ii / kT.

Parameters in this module: n_s (mol/kg) for both gases; for each gas M_i (bar), r_i and w_i = r_i W_ii / kT
(Table 4 lists r W / k in K); and kappa = r_1 r_2 W_12 / kT of the binary pair (Table 5 lists r_1 r_2 W_12 / k).
Then r_1 W_12 theta_2 / kT = kappa theta_2 / r_2. kappa comes from binary data by the linear least squares of
eqs 13 and 14:

    Y = ln[f_1 f_2 (1 - Theta)**(r_1 + r_2) / (M_1 M_2 theta_1 theta_2)] - w_1 theta_1 - w_2 theta_2
    X = theta_1 / r_1 + theta_2 / r_2,   Y = kappa X

Here f_i is the partial fugacity in bar (y_i P in the paper) and q is in mol/kg.

Workflow MSL_W_binary: joint pure-component fits with a common n_s, then kappa from binary calibration states.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares, minimize
from scipy.special import expit

from ..core._cohort_equations import multisite

IDS = {"MSL_W_binary"}
# Bounds of the site number r of a fit, as for the workflow multisite_Langmuir.
SITES = (1., 20.)
# The pure-component isotherm is monotone if w > -(1 + sqrt(r))**2. A fit keeps w >= -LOOP_MARGIN (1 + sqrt(r))**2.
LOOP_MARGIN = 0.98
LARGEST_OMEGA = 5.


def _softplus(v):
    return np.logaddexp(0., v)


def critical_interaction(sites):
    """Smallest w = r W / kT of a monotone pure-component isotherm of eq 8: -(1 + sqrt(r))**2."""
    return -(1. + math.sqrt(sites)) ** 2


def pure_log_fugacity(coverage, log_m, sites, w):
    """Eq 8 with one gas: ln f = ln M + ln theta - r ln(1 - theta) + w theta."""
    theta = np.asarray(coverage, dtype=float)
    return log_m + np.log(theta) - sites * np.log1p(-theta) + w * theta


def pure_coverage(fugacity, log_m, sites, w):
    """Inverse of eq 8 with one gas: theta at fugacity f (array). Requires r >= 1 and a monotone isotherm."""
    f = np.atleast_1d(np.asarray(fugacity, dtype=float))
    out = np.zeros_like(f)
    positive = f > 0
    if not positive.any():
        return out
    log_f = np.log(f[positive])
    # In u = logit(theta): g(u) = ln M + u + (r - 1) softplus(u) + w expit(u) - ln f increases with u.
    upper = log_f - log_m - min(w, 0.) + 1e-9
    reach = log_f - log_m - (sites - 1.) * math.log(2.) - max(w, 0.)
    lower = np.minimum(reach, reach / sites) - 1e-9
    u = .5 * (lower + upper)
    for _ in range(200):
        theta = expit(u)
        g = log_m + u + (sites - 1.) * _softplus(u) + w * theta - log_f
        lower, upper = np.where(g < 0, u, lower), np.where(g > 0, u, upper)
        slope = 1. + (sites - 1.) * theta + w * theta * (1. - theta)
        step = u - g / slope
        bisect = .5 * (lower + upper)
        new = np.where((step > lower) & (step < upper), step, bisect)
        if np.all(np.abs(new - u) <= 1e-13 * (1. + np.abs(u))):
            u = new
            break
        u = new
    out[positive] = expit(u)
    return out


@dataclass(frozen=True)
class Interacting:
    """Binary model of eq 12. pure rows are (ln M_i, r_i, w_i); capacity is n_s; kappa is r_1 r_2 W_12 / kT."""

    capacity: float
    pure: np.ndarray
    kappa: float
    windows: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.pure, dtype=float)
        if (p.shape != (2, 3) or not np.isfinite(p).all() or not math.isfinite(self.capacity)
                or not math.isfinite(self.kappa) or self.capacity <= 0 or np.any(p[:, 1] < 1.)):
            raise ValueError("The interacting multisite model needs finite n_s > 0, ln M_i, r_i >= 1 and w_i.")
        if any(w <= critical_interaction(r) for _, r, w in p):
            raise ValueError("A pure-component isotherm of eq 8 must be monotone: w_i > -(1 + sqrt(r_i))**2.")

    def _matrix(self):
        p = np.asarray(self.pure, dtype=float)
        # Second derivatives of the interaction energy per site with respect to n_i = theta_i / r_i.
        return np.array([[p[0, 1] * p[0, 2], self.kappa], [self.kappa, p[1, 1] * p[1, 2]]])

    def residual(self, coverage, log_f):
        """ln f_i of eq 12 minus the given ln f_i."""
        theta = np.asarray(coverage, dtype=float)
        p = np.asarray(self.pure, dtype=float)
        sites = p[:, 1]
        # r_i sum_j W_ij theta_j / kT = (A n)_i with n_j = theta_j / r_j and A of _matrix.
        return (p[:, 0] + np.log(theta) - sites * math.log1p(-theta.sum())
                + self._matrix() @ (theta / sites) - log_f)

    def _potential(self, u, log_f):
        """Grand potential per site in u = softmax coordinates of (theta_1, theta_2, 1 - Theta), and gradient."""
        p = np.asarray(self.pure, dtype=float)
        sites = p[:, 1]
        log_total = float(np.logaddexp.reduce(np.r_[0., u]))
        log_theta, log_vacant = u - log_total, -log_total
        theta = np.exp(log_theta)
        n = theta / sites
        a = self._matrix()
        constant = p[:, 0] + sites - 1. - log_f
        value = (math.exp(log_vacant) * log_vacant + n @ log_theta + .5 * n @ a @ n + n @ constant)
        gradient_n = log_theta - sites * log_vacant + a @ n + p[:, 0] - log_f
        # d n_i / d u_k = theta_i (delta_ik - theta_k) / r_i.
        jacobian = (np.diag(theta) - np.outer(theta, theta)) / sites[:, None]
        return value, jacobian.T @ gradient_n

    def coverage(self, partial_f_bar):
        """Equilibrium (theta_1, theta_2): the lowest stationary point of the grand potential per site."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        p = np.asarray(self.pure, dtype=float)
        if f[0] == 0 or f[1] == 0:
            theta = np.zeros(2)
            for i in (0, 1):
                if f[i] > 0:
                    theta[i] = pure_coverage(f[i], *p[i])[0]
            return theta
        log_f = np.log(f)
        # Starting points: the multisite Langmuir solution without interactions (eq 6) and two filled states.
        ideal = multisite(f, self.capacity, p[:, 1], np.exp(-p[:, 0]) / p[:, 1]) * p[:, 1] / self.capacity
        starts = [ideal, np.array([.9, .05]), np.array([.05, .9])]
        best = None
        for theta in starts:
            theta = np.clip(theta, 1e-300, None)
            u0 = np.log(theta) - math.log(max(1. - theta.sum(), 1e-300))
            found = minimize(self._potential, u0, args=(log_f,), jac=True, method="BFGS",
                             options={"gtol": 1e-12, "maxiter": 400})
            theta = self._polish(found.x, log_f)
            if theta is None:
                continue
            u = np.log(theta) - math.log1p(-theta.sum())
            value = self._potential(u, log_f)[0]
            if best is None or value < best[0] - 1e-12:
                best = (value, theta)
        if best is None:
            raise ValueError("The equations of eq 12 have no stable solution at this state.")
        return best[1]

    def _polish(self, u, log_f):
        """Newton steps on eq 12 in theta. Returns None if the point is not a stable solution."""
        log_total = float(np.logaddexp.reduce(np.r_[0., u]))
        theta = np.exp(u - log_total)
        sites = np.asarray(self.pure, dtype=float)[:, 1]
        a = self._matrix()
        for _ in range(50):
            r = self.residual(theta, log_f)
            vacant = 1. - theta.sum()
            # d ln f_i / d theta_j.
            jac = np.diag(1. / theta) + sites[:, None] / vacant + a / sites[None, :]
            step = np.linalg.solve(jac, -r)
            scale = 1.
            while np.any(theta + scale * step <= 0) or (theta + scale * step).sum() >= 1.:
                scale /= 2.
            theta = theta + scale * step
            if np.all(np.abs(scale * step) <= 1e-14 * theta):
                break
        if np.max(np.abs(self.residual(theta, log_f))) > 1e-9:
            return None
        vacant = 1. - theta.sum()
        # Hessian of the grand potential in n = theta / r (Table 2): diag(1 / n) + r r^T / (1 - Theta) + A.
        hessian = np.diag(sites / theta) + np.outer(sites, sites) / vacant + a
        if np.any(np.linalg.eigvalsh(hessian) <= 0):
            return None
        return theta

    def loading(self, partial_f_bar):
        return self.capacity * self.coverage(partial_f_bar) / np.asarray(self.pure, dtype=float)[:, 1]

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        q = self.loading(f)
        outside = bool(np.any((f > 0) & ((f < self.windows[:, 0] * (1 - 1e-10))
                                         | (f > self.windows[:, 1] * (1 + 1e-10)))))
        return float(q[0]), float(q[1]), outside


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


def _unpack(v, f_scale):
    """v = (ln(M / f_max), r, omega) with w = omega (1 + sqrt(r))**2."""
    log_m = v[0] + math.log(f_scale)
    return log_m, v[1], v[2] * (1. + math.sqrt(v[1])) ** 2


def fit_pure(pure):
    """Fit eq 8 to both pure gases with a common site capacity n_s (eq 7).

    Conventions that the paper does not fix in this form. The paper minimizes the relative pressure residuals
    of eq 11 and imposes eq 7 by a nested minimization. Here one least squares problem holds the absolute
    loading residuals of both gases with equal weight; n_s enters linearly and is eliminated. 1 <= r <= 20 as
    in multisite_Langmuir, and w >= -0.98 (1 + sqrt(r))**2 so that each pure-component isotherm is monotone.
    Returns n_s, the rows (ln M_i, r_i, w_i) and the sum of squares.
    """
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    data = [_data(f, q) for f, q in pure]
    q_scale = max(q.max() for _, q in data)
    f_scales = [f.max() for f, _ in data]
    target = np.r_[data[0][1], data[1][1]] / q_scale
    bounds = ([-30., SITES[0], -LOOP_MARGIN], [30., SITES[1], LARGEST_OMEGA])

    def shapes(v):
        rows = [_unpack(v[3 * i:3 * i + 3], f_scales[i]) for i in (0, 1)]
        return np.r_[pure_coverage(data[0][0], *rows[0]) / rows[0][1], pure_coverage(data[1][0], *rows[1]) / rows[1][1]]

    def capacity(v):
        g = shapes(v)
        return float(g @ target / (g @ g))

    def residual(v):
        return capacity(v) * shapes(v) - target

    # Independent fits of each gas give the starting points of the joint fit.
    single = []
    for (f, q), f_scale in zip(data, f_scales):
        scaled = q / q_scale

        def one(v, f=f, f_scale=f_scale, scaled=scaled):
            log_m, sites, w = _unpack(v, f_scale)
            g = pure_coverage(f, log_m, sites, w) / sites
            return float(g @ scaled / (g @ g)) * g - scaled

        found = None
        for log_m in (-2., 1., 4.):
            for sites in (1.2, 3., 8.):
                for omega in (0., .3):
                    trial = least_squares(one, [log_m, sites, omega], bounds=(bounds[0], bounds[1]), x_scale="jac",
                                          ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=300)
                    if trial.success and (found is None or trial.cost < found.cost):
                        found = trial
        if found is None:
            raise ValueError("The pure-component fit of eq 8 did not converge.")
        single.append(found.x)
    found = None
    joint_bounds = (bounds[0] * 2, bounds[1] * 2)
    for shift in (0., -1., 1.):
        start = np.r_[single[0], single[1]]
        start[0] += shift
        start[3] += shift
        trial = least_squares(residual, np.clip(start, *joint_bounds), bounds=joint_bounds, x_scale="jac",
                              ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=2000)
        if trial.success and (found is None or trial.cost < found.cost):
            found = trial
    if found is None:
        raise ValueError("The joint pure-component fit of eq 8 with a common n_s did not converge.")
    rows = np.array([_unpack(found.x[3 * i:3 * i + 3], f_scales[i]) for i in (0, 1)])
    return capacity(found.x) * q_scale, rows, float(2. * found.cost * q_scale ** 2)


def fit_interaction(capacity, rows, calibration):
    """Eqs 13 and 14: kappa = r_1 r_2 W_12 / kT by linear least squares through the origin.

    Convention: each calibration state has equal weight; the measured loadings give theta_i = q_i r_i / n_s.
    """
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape != q.shape or f.shape[1] != 2 or len(f) == 0 or not np.isfinite(f).all()
            or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q <= 0)):
        raise ValueError("Calibration needs arrays of shape (states, 2) with positive fugacities and loadings.")
    log_m, sites, w = np.asarray(rows, dtype=float).T
    theta = q * sites / capacity
    vacant = 1. - theta.sum(axis=1)
    if np.any(vacant <= 0):
        raise ValueError("A calibration state covers all sites (Theta >= 1) for the fitted n_s and r_i.")
    y = (np.log(f).sum(axis=1) + sites.sum() * np.log(vacant) - log_m.sum() - np.log(theta).sum(axis=1)
         - theta @ w)                                                             # eq 14
    x = theta @ (1. / sites)                                                      # eq 14
    return float(x @ y / (x @ x))                                                 # eq 13


def train(workflow, pure, calibration=None):
    """Fit eq 8 to both gases with a common n_s, then kappa from the binary calibration (eqs 13 and 14).

    The flag reports a partial fugacity outside the fitted range of that gas.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown Martinez and Basmadjian workflow {workflow!r}.")
    capacity, rows, _ = fit_pure(pure)
    kappa = fit_interaction(capacity, rows, calibration)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return Interacting(float(capacity), rows, kappa, np.asarray(windows))
