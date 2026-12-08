"""Binary vacancy solution theory at one temperature.

Wilson activities follow Suwanayuen & Danner (doi:10.1002/aic.690260113).
Flory–Huggins activities follow Cochran et al. (doi:10.1002/aic.690310214).
The original closure averages pure capacities using vacancy-free adsorbed
mole fractions. The shared variant (doi:10.1007/s10450-026-00678-z) jointly
fits a common capacity to the two pure-component isotherms. No gas–gas interaction
parameter is fitted. The unequal-capacity closure does not in general recover
the pure Henry coefficients along every dilute binary composition.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, least_squares, root
from scipy.special import expit


IDS = {f"VST_{family}_{mode}" for family in ("Wilson", "FH")
       for mode in ("original", "shared")}


def _pure_correction(family, theta, interaction):
    """Activity correction to log(fH/Q) = log(theta/(1-theta)) + correction."""
    if family == "FH":
        alpha = interaction[0] - 1
        d = 1 + alpha * theta
        return alpha**2 * theta / d, alpha**2 / d**2
    lv, vl = interaction
    a, b = 1 - lv, vl - 1
    di, dv = lv + a * theta, 1 + b * theta
    correction = (np.log(dv * lv / di) - theta * a / di
                  + theta * b * vl / dv)
    slope = b / dv - a / di - a * lv / di**2 + b * vl / dv**2
    return correction, slope


def _pure_loading(family, p, parameters):
    """Invert the unary fugacity relation on log occupied-to-vacant odds."""
    cap, henry, *activity = parameters
    p = np.asarray(p, dtype=float)
    values = np.zeros(p.shape)
    active = p > 0
    if not np.any(active):
        return values
    target = np.log(p[active]) + np.log(henry / cap)
    odds = target.copy()
    for _ in range(35):
        th = expit(odds)
        corr, slope = _pure_correction(family, th, activity)
        err = odds + corr - target
        if np.max(abs(err)) <= 1e-11:
            break
        derivative = 1 + slope * th * expit(-odds)
        odds -= np.clip(err / np.maximum(derivative, 1e-12), -4, 4)
    residual = odds + _pure_correction(family, expit(odds), activity)[0] - target
    for i in np.flatnonzero(np.abs(residual) > 1e-9):
        def equation(u):
            return u + _pure_correction(family, expit(u), activity)[0] - target[i]
        width = 16.
        for _ in range(12):
            if equation(target[i] - width) < 0 < equation(target[i] + width):
                break
            width *= 2
        odds[i] = brentq(equation, target[i] - width, target[i] + width)
    values[active] = cap * expit(odds)
    return values


@dataclass(frozen=True)
class VacancyPrediction:
    """Parameters per gas are (Q, H, Lambda_iv, Lambda_vi) or (Q, H, size).

    Q is in mol/kg, H is in mol/kg/bar and the activity parameters are
    dimensionless. The callable solves for a stationary equilibrium at the
    supplied gas fugacities. A successful root is not a phase-stability test.
    """

    workflow: str
    parameters: tuple
    fit_ranges_bar: tuple

    def __post_init__(self):
        if self.workflow not in IDS:
            raise ValueError(f"Unknown vacancy workflow: {self.workflow}")
        par = np.asarray(self.parameters, dtype=float)
        n = 4 if self.family == "Wilson" else 3
        if par.shape != (2, n) or not np.isfinite(par).all() or np.any(par <= 0):
            raise ValueError("Vacancy parameters must be finite and positive for both gases")
        if self.workflow.endswith("_shared") and par[0, 0] != par[1, 0]:
            raise ValueError("The shared-capacity model requires identical capacities")
        ranges = np.asarray(self.fit_ranges_bar, dtype=float)
        if (ranges.shape != (2, 2) or not np.isfinite(ranges).all() or
                np.any(ranges <= 0) or np.any(ranges[:, 0] > ranges[:, 1])):
            raise ValueError("Each gas requires an ordered positive fit range in bar")

    @property
    def family(self):
        return self.workflow.split("_")[1]

    def pure_loading(self, component, fugacity_bar):
        p = np.asarray(fugacity_bar, dtype=float)
        if component not in (0, 1) or not np.isfinite(p).all() or np.any(p < 0):
            raise ValueError("Specify gas index 0 or 1 and finite nonnegative fugacities")
        return _pure_loading(self.family, p, self.parameters[component])

    def _mixture_state(self, u):
        # u_i = ln(X_i/X_v). Calculate x_i separately to retain its dilute limit.
        log_odds = np.logaddexp(u[0], u[1])
        x = np.exp(u - log_odds)
        theta, xv = expit(log_odds), expit(-log_odds)
        log_xv = -np.logaddexp(0., log_odds)
        par = np.asarray(self.parameters)
        cap, henry = par[:, 0], par[:, 1]
        qm = x @ cap
        if self.family == "Wilson":
            lv, vl = par[:, 2], par[:, 3]
            avg_vl = x @ vl
            delta = theta * (avg_vl - 1)
            di, dv = theta + xv * lv, xv + theta * avg_vl
            diff = (np.log(lv / di) + vl - theta * np.sum(x / di)
                    - xv * vl / dv)
            vacancy_extra = theta * np.sum(x * (1 - lv * avg_vl) / (dv * di))
        else:
            size = par[:, 2]
            delta = theta * (x @ (size - 1))
            diff = -np.log1p(delta) + size * delta / (1 + delta)
            vacancy_extra = 0.
        # gamma_v = O(theta^2); working with log(activity_v)/theta keeps
        # the composition-dependent-capacity term finite as the bed empties.
        vacancy_common = -np.log1p(delta) + delta / (1 + delta)
        log_av_over_theta = ((log_xv + vacancy_common) / theta + vacancy_extra
                             if theta else -1.)
        log_gamma_v = vacancy_common + theta * vacancy_extra
        logf = (np.log(cap / henry) + u + diff - log_gamma_v
                + (cap - qm) / qm * log_av_over_theta)
        return logf, qm * theta * x

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Two finite nonnegative partial fugacities in bar are required")
        extra = any(fi > 0 and not (lo <= fi <= hi)
                    for fi, (lo, hi) in zip(f, self.fit_ranges_bar))
        if not f.all():
            return (float(self.pure_loading(0, f[0])),
                    float(self.pure_loading(1, f[1])), extra)
        target = np.log(f)
        par = np.asarray(self.parameters)
        seed = target + np.log(par[:, 1] / par[:, 0])

        def residual(u):
            return self._mixture_state(u)[0] - target

        def acceptable(u):
            if not np.isfinite(u).all():
                return False
            err = residual(u)
            return np.isfinite(err).all() and np.max(np.abs(err)) <= 1e-8

        sol = root(residual, seed, tol=1e-10)
        if not acceptable(sol.x):
            sol = least_squares(residual, seed, ftol=1e-12, xtol=1e-12, gtol=1e-12)
        if not acceptable(sol.x):
            raise ValueError("Vacancy mixture solver could not recover the specified fugacities")
        q = self._mixture_state(sol.x)[1]
        return float(q[0]), float(q[1]), extra


def _training_data(series, nparams):
    p, q = (np.asarray(v, dtype=float) for v in series)
    if (p.ndim != 1 or q.shape != p.shape or not np.isfinite(p).all() or
            not np.isfinite(q).all() or np.any(p < 0) or np.any(q < 0)):
        raise ValueError("Pure-component data require paired finite nonnegative fugacities and loadings")
    if np.any((p == 0) & (q != 0)):
        raise ValueError("Nonzero absolute loading at zero fugacity")
    idx = np.argsort(p[p > 0], kind="stable")
    q, p = q[p > 0][idx], p[p > 0][idx]
    if len(np.unique(p)) < nparams or not q.any():
        raise ValueError(f"Need at least {nparams} distinct positive fugacities and detectable uptake")
    return p, q


def train(workflow, pure, calibration=None):
    """Fit both pure-component isotherms at one T. Every gas receives equal RMS weight.

    Ten deterministic starts span low and high capacity and activity
    parameters. Binary calibration data never enter these four routes.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown vacancy workflow: {workflow}")
    if calibration is not None:
        raise ValueError("Vacancy fits use unary observations only")
    if len(pure) != 2:
        raise ValueError("Exactly two pure-component isotherms are required")
    family = workflow.split("_")[1]
    npar = 4 if family == "Wilson" else 3
    data = [_training_data(s, npar) for s in pure]
    maxima = np.asarray([q.max() for p, q in data])
    scales = [np.linalg.norm(q) for p, q in data]
    henry = [q[np.flatnonzero(q)[0]] / p[np.flatnonzero(q)[0]] for p, q in data]
    cap_upper = max(100., 20 * maxima.max())
    shared = workflow.endswith("_shared")
    ncap = 1 if shared else 2
    cap_seed = np.array([maxima.max()]) if shared else maxima
    lower = np.r_[np.log(cap_seed * 1.000001), np.tile([-20.] + [-4.] * (npar - 2), 2)]
    upper = np.r_[np.full(ncap, np.log(cap_upper)), np.tile([20.] + [4.] * (npar - 2), 2)]

    def unpack(log_params):
        z = np.exp(log_params)
        caps = np.repeat(z[0], 2) if shared else z[:2]
        return np.column_stack((caps, z[ncap:].reshape(2, npar - 1)))

    # The finite-difference Jacobian changes one parameter at a time. The parameters of the other gas then
    # do not change, so its residuals come from this cache. The values are the same as a new calculation.
    cache = ({}, {})

    def gas_residual(gas, v):
        key = v.tobytes()
        if key not in cache[gas]:
            if len(cache[gas]) >= 16:
                cache[gas].clear()
            p, q = data[gas]
            cache[gas][key] = (_pure_loading(family, p, v) - q) / scales[gas]
        return cache[gas][key]

    def residual(log_params):
        params = unpack(log_params)
        return np.concatenate([gas_residual(gas, v) for gas, v in enumerate(params)])

    interactions = ([(1., 1.), (.2, .2), (5., 5.), (.2, 5.), (5., .2)]
                    if family == "Wilson" else [(.1,), (.5,), (1.,), (2.,), (10.,)])
    best = None
    for factor in (1.1, 4.):
        for interaction in interactions:
            initial = list(cap_seed * factor)
            for h in henry:
                initial.extend((h, *interaction))
            start = np.clip(np.log(initial), lower + 1e-8, upper - 1e-8)
            opt = least_squares(residual, start, bounds=(lower, upper), max_nfev=600,
                                ftol=1e-9, xtol=1e-9, gtol=1e-8)
            # Keep a start that stops at the evaluation limit too: it may have the lowest cost.
            if np.isfinite(opt.cost) and (best is None or opt.cost < best.cost):
                best = opt
            if best is not None and best.cost < 1e-23:
                break
        if best is not None and best.cost < 1e-23:
            break
    if best is None:
        raise ValueError("Vacancy pure-component isotherm parameter optimization gave no finite cost")
    return VacancyPrediction(workflow, tuple(map(tuple, unpack(best.x))),
                             tuple((p[0], p[-1]) for p, q in data))
