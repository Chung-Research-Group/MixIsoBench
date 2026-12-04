"""Equal-coverage correlation of Masukawa and Kobayashi for a binary mixture on a heterogeneous adsorbent.

Source: S. Masukawa and R. Kobayashi, AIChE J. 14, 740 (1968), DOI 10.1002/aic.690140512.
The code uses eqs 7, 12a, 13a and 14 of the paper (mobile film), which have the same form as eqs 23, 28a, 29a and
30 (immobile film), and the pure-gas eqs 5a and 6a (21 and 22 for one gas) through the relation given below.

Correlation of the paper. N_1, N_2 are the loadings, alpha = b_1 / b_2 (mobile) or m_1 / m_2 (immobile) is the
size ratio, N* = N_1 + N_2 / alpha (eq 14), and Xi(N*) is one function of the coverage (eqs 7 and 15):

    ln(f_1 / N_1) = ln(f_10 / N_10) - (N_2 / alpha) Xi'(N*)                 (eq 12a or 28a)
    ln(f_2 / N_2) = ln(f_20 / N_20) + (N_1 / alpha) Xi'(N*)                 (eq 13a or 29a)
    Xi(N*)        = ln(f_1 / N_1) - alpha ln(f_2 / N_2)                     (eq 7 or 23)

The pure values are at the coverage of the mixture: N_10 = N* for gas 1 and N_20 = alpha N* for gas 2. The two
models of the paper give this one correlation. They differ in the spreading pressure, which this module does
not compute, so there is one workflow.

The function Xi. The paper takes Xi from a plot of the right side of eq 7 against N* for mixture data, which
must include mixtures with a trace of each gas, and it varies alpha until the points of all compositions fall
on one curve. It does not give an equation for that curve. This module does NOT use that procedure. It uses a
relation that follows from eqs 5a, 6a and 7 of the paper (and in the same way from eqs 21 to 23) but is not
printed there. With g_i = ln(f_i0 / N_i0) of the pure gases at the same coverage:

    d[N* Xi(N*)] / dN* = g_1 - alpha g_2

With psi_i the reduced spreading pressure of pure gas i (the integral of its loading over ln f), this gives

    N* Xi'(N*) = T(N*) = [psi_1(N*) - psi_2(alpha N*)] / N* - (1 - alpha)
    Xi(N*)     = g_1 - alpha g_2 - T(N*)

and, with w = N_1 / N*, the working form of eqs 12a and 13a:

    f_1 = w f_10(N*) exp[-(1 - w) T],    f_2 = (1 - w) f_20(alpha N*) exp[(w / alpha) T]

With this Xi the loadings obey dq_1/dln f_2 = dq_2/dln f_1, the correlation is exact for eqs 5 and 6 and for
eqs 21 and 22 of the paper with any energy functions, and the mixture needs only the two pure-component isotherms and
alpha. The pure-component isotherms do not fix alpha. It is fitted to binary data.

Properties: the Henry law of the two pure gases at low coverage; the pure-component isotherm for one gas; x = y for two
equal gases with alpha = 1; the other order of the gases gives 1 / alpha.

Conventions that the paper does not fix:

* Pure-component isotherm: Toth with an exponent of at most one, fitted to absolute loading residuals. The mixture is
  limited to N* below the smaller of the capacities q_1 and q_2 / alpha of the two fits. If alpha is not the
  ratio q_2 / q_1, one pure gas cannot reach its own saturation in a mixture, and a state close to the
  saturation of that gas has no solution (ValueError).
* alpha is fitted to the two loadings of the calibration states, each divided by its root-mean-square
  calibration loading. The paper chooses alpha for the smallest scatter of the points of eq 7; the function
  xi_deviation gives that scatter for a fitted model.
* The solver starts from the solution without the term T and, if that fails, follows the solution from the
  Henry limit. It does not test for a second solution.
"""
import math

import numpy as np
from scipy.optimize import brentq, root

from ..core._solution import PureIsotherm
from ..adsorbed_solution.activity import _best_fit
from ..core.models import fit_pure

IDS = {"Masukawa"}
# Largest residual of eqs 12a and 13a, in ln(fugacity), that counts as a solution.
TOLERANCE = 1e-9
# Range of the fitted size ratio.
ALPHA_RANGE = (0.05, 20.)
# The path from the Henry limit starts at this fraction of the largest N*.
START_COVERAGE = 1e-6
# Largest value of logit(N* / limit) in the solver. The loading is then within 1e-13 of the limit.
LARGEST_LOGIT = 30.


class _AtLoading:
    """Langmuir or Toth isotherm as a function of the loading: ln(fugacity) and reduced spreading pressure."""

    def __init__(self, curve):
        if curve.family not in ("L", "T"):
            raise ValueError("The Masukawa correlation is implemented for Langmuir and Toth pure-component isotherms.")
        self.curve = curve
        self.capacity = float(curve.parameters[0])
        self.henry = float(curve.parameters[0] * curve.parameters[1])
        self.exponent = 1. if curve.family == "L" else float(curve.parameters[2])

    def at_loading(self, loading):
        if not 0. < loading < self.capacity:
            raise ValueError("The loading is outside the capacity of the pure-component isotherm.")
        log_fraction = math.log(loading / self.capacity)
        vacancy = -math.expm1(self.exponent * log_fraction)
        if vacancy <= 0.:
            raise ValueError("The loading is outside the capacity of the pure-component isotherm.")
        logf = log_fraction - math.log(self.curve.parameters[1]) - math.log(vacancy) / self.exponent
        return logf, self.curve.evaluate_log(logf)[2]


class MasukawaKobayashi:
    """Eqs 12a and 13a of the paper with Xi from the pure-component isotherms. alpha is b_1 / b_2 or m_1 / m_2.

    pure holds two PureIsotherm objects of family "L" or "T", or two objects with the attributes capacity
    (mol/kg) and henry (mol/kg/bar) and the method at_loading(n) -> (ln f, reduced spreading pressure).
    """

    def __init__(self, pure, alpha):
        if len(pure) != 2:
            raise ValueError("Two pure-component isotherms are required.")
        if not math.isfinite(alpha) or alpha <= 0:
            raise ValueError("The size ratio alpha must be positive and finite.")
        self.pure = tuple(_AtLoading(gas) if isinstance(gas, PureIsotherm) else gas for gas in pure)
        self.alpha = float(alpha)
        # N* of pure gas 1 at its capacity and of pure gas 2 at its capacity.
        self.limit = min(self.pure[0].capacity, self.pure[1].capacity / self.alpha)

    def _reference(self, nstar):
        """ln f of both pure gases at the coverage of the mixture, and T = N* Xi'(N*)."""
        logf1, potential1 = self.pure[0].at_loading(nstar)
        logf2, potential2 = self.pure[1].at_loading(self.alpha * nstar)
        return logf1, logf2, (potential1 - potential2) / nstar - (1. - self.alpha)

    def xi(self, nstar):
        """Xi(N*) of eqs 7 and 15, from the pure-component isotherms."""
        logf1, logf2, t = self._reference(nstar)
        return logf1 - math.log(nstar) - self.alpha * (logf2 - math.log(self.alpha * nstar)) - t

    def log_fugacity(self, loading):
        """ln f_1 and ln f_2 (bar) at two positive loadings (mol/kg): eqs 12a and 13a."""
        q = np.asarray(loading, dtype=float)
        if q.shape != (2,) or not np.isfinite(q).all() or np.any(q <= 0):
            raise ValueError("Two finite, positive loadings are required.")
        nstar = q[0] + q[1] / self.alpha                                             # eq 14
        if nstar >= self.limit:
            raise ValueError("The loadings are outside the capacity of the pure-component isotherms at this alpha.")
        logf1, logf2, t = self._reference(nstar)
        slope = t / nstar                                                            # Xi'(N*)
        return np.array([math.log(q[0] / nstar) + logf1 - q[1] / self.alpha * slope,              # eq 12a
                         math.log(q[1] / (self.alpha * nstar)) + logf2 + q[0] / self.alpha * slope])  # eq 13a

    def _residual(self, u, logf):
        """Eqs 12a and 13a in the unknowns logit(N* / limit) and logit(w), w = N_1 / N*."""
        s, z = min(u[0], LARGEST_LOGIT), u[1]
        logf1, logf2, t = self._reference(self.limit / (1. + math.exp(-s)))
        w = 1. / (1. + math.exp(-z))
        return np.array([-np.logaddexp(0., -z) + logf1 - (1. - w) * t - logf[0],
                         -np.logaddexp(0., z) + logf2 + w / self.alpha * t - logf[1]])

    def _correct(self, start, logf):
        try:
            solution = root(self._residual, start, args=(logf,), method="hybr", options={"xtol": 1e-13})
            if solution.x[0] < LARGEST_LOGIT and np.abs(self._residual(solution.x, logf)).max() < TOLERANCE:
                return solution.x
        except (ValueError, OverflowError, FloatingPointError):
            pass
        return None

    def _ideal_start(self, logf):
        """Solution without the term T: f_1 / f_10(N*) + f_2 / f_20(alpha N*) = 1."""
        def closure(s):
            nstar = self.limit / (1. + math.exp(-s))
            return float(np.logaddexp(logf[0] - self.pure[0].at_loading(nstar)[0],
                                      logf[1] - self.pure[1].at_loading(self.alpha * nstar)[0]))
        try:
            if closure(-60.) <= 0. or closure(LARGEST_LOGIT) >= 0.:
                return None
            s = brentq(closure, -60., LARGEST_LOGIT, xtol=1e-13, rtol=1e-13)
            log_w = logf[0] - self.pure[0].at_loading(self.limit / (1. + math.exp(-s)))[0]
            return np.array([s, log_w - math.log(-math.expm1(log_w))])
        except (ValueError, OverflowError, FloatingPointError):
            return None

    def _follow(self, logf):
        """Follow the solution from the Henry limit along the ray lambda f, lambda from near zero to one."""
        henry = np.array([gas.henry for gas in self.pure]) * np.exp(logf)
        dilute = henry[0] + henry[1] / self.alpha
        position = min(0., math.log(START_COVERAGE * self.limit / dilute))
        nstar = dilute * math.exp(position)
        u = np.array([math.log(nstar / (self.limit - nstar)), math.log(henry[0] * self.alpha / henry[1])])
        u = self._correct(u, logf + position)
        step = 1.
        while u is not None and position < 0.:
            size = min(step, -position)
            trial = self._correct(u, logf + position + size)
            if trial is None or np.abs(trial - u).max() > 3. * max(size, .5):
                step = .5 * size
                if step < 1e-6:
                    return None
                continue
            u, position, step = trial, position + size, 2. * size
        return u

    def state(self, fugacity):
        """Loadings n (mol/kg) and the pure reference fugacities P0 (bar) at the partial fugacities (bar)."""
        f = np.asarray(fugacity, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading, reference = np.zeros(2), np.full(2, np.nan)
        present = f > 0
        if not present.any():
            return {"n": loading, "P0": reference, "nstar": 0.}
        if not present.all():
            i = int(np.argmax(present))
            loading[i], reference[i] = self._pure_loading(i, float(f[i])), f[i]
            return {"n": loading, "P0": reference, "nstar": loading[i] if i == 0 else loading[i] / self.alpha}
        logf = np.log(f)
        start = self._ideal_start(logf)
        u = self._correct(start, logf) if start is not None else None
        if u is None:
            u = self._follow(logf)
        if u is None:
            raise ValueError("The Masukawa correlation has no solution on the branch from the Henry limit at "
                             "this state. The pure gases at the coverage of the mixture are limited by the "
                             "capacities q_1 and q_2 / alpha of the pure-component fits.")
        nstar = self.limit / (1. + math.exp(-u[0]))
        w = 1. / (1. + math.exp(-u[1]))
        logf1, logf2, _ = self._reference(nstar)
        return {"n": np.array([w * nstar, self.alpha * (1. - w) * nstar]),
                "P0": np.exp([logf1, logf2]), "nstar": nstar}

    def _pure_loading(self, i, fugacity):
        gas = self.pure[i]
        if isinstance(gas, _AtLoading):
            return gas.curve.loading(fugacity)
        target = math.log(fugacity)
        s = brentq(lambda v: gas.at_loading(gas.capacity / (1. + math.exp(-v)))[0] - target, -60., LARGEST_LOGIT,
                   xtol=1e-13, rtol=1e-13)
        return gas.capacity / (1. + math.exp(-s))

    def __call__(self, fugacity):
        return self.state(fugacity)["n"]


def xi_deviation(model, calibration):
    """Root-mean-square deviation of the points of eq 7 from Xi(N*): the criterion of Table 2 of the paper."""
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    points = np.log(f[:, 0] / q[:, 0]) - model.alpha * np.log(f[:, 1] / q[:, 1])
    nstar = q[:, 0] + q[:, 1] / model.alpha
    return float(np.sqrt(np.mean((points - np.array([model.xi(n) for n in nstar])) ** 2)))


def fit_model(pure_fits, calibration):
    """Fit the size ratio alpha to the two loadings of the binary calibration states at one temperature."""
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q < 0)):
        raise ValueError("Calibration requires positive fugacities and both component loadings.")
    scale = np.sqrt(np.mean(q * q, axis=0))
    if np.any(scale == 0):
        raise ValueError("Both components need a positive calibration loading.")
    pure_fits = tuple(pure_fits)
    base = MasukawaKobayashi(pure_fits, 1.)

    def residual(v):
        try:
            model = MasukawaKobayashi(base.pure, math.exp(v[0]))
            return ((np.array([model(state) for state in f]) - q) / scale).ravel()
        except (ValueError, OverflowError, FloatingPointError):
            return np.full(q.size, 1.e5)

    # The ratio of the capacities is the value at which both pure gases reach saturation at the same coverage.
    capacity_ratio = math.log(base.pure[1].capacity / base.pure[0].capacity)
    starts = [(capacity_ratio,), (0.,), (.7,), (-.7,), (1.5,), (-1.5,)]
    bounds = [[math.log(ALPHA_RANGE[0])], [math.log(ALPHA_RANGE[1])]]
    return MasukawaKobayashi(base.pure, math.exp(_best_fit(residual, starts, bounds)[0]))


def train(workflow, pure, calibration=None):
    """Fit two Toth isotherms and the size ratio. Return predict(fugacities) -> (q1, q2, outside); the flag
    reports a pure reference fugacity (pure gas at the coverage of the mixture) outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Masukawa workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        if len(np.unique(f[f > 0])) < 4:
            raise ValueError("Four distinct positive fugacities are required for each pure-component isotherm.")
    fits = [fit_pure("toth", f, q) for f, q in pure]
    model = fit_model([PureIsotherm("T", fit.parameters) for fit in fits], calibration)

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(p > 0 and (p < fit.f_min * (1 - 1e-10) or p > fit.f_max * (1 + 1e-10))
                      for p, fit in zip(state["P0"], fits))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    predict.model = model
    return predict
