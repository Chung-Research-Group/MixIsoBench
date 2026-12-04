"""Lattice theory correlation of Lee for binary adsorption in a fixed micropore volume.

Source: A. K. K. Lee, Can. J. Chem. Eng. 51, 688 (1973), DOI 10.1002/cjce.5450510611.
The code uses eqs 13, 14b, 16 to 18 and 20 to 26 of the paper.

Equations of the paper. V_p is the adsorption volume, n_i(p) the pure-component isotherm of gas i, p_i the partial
pressure, P the total pressure, x_i the adsorbed mole fraction:

    V_i(p)  = V_p / n_i(p)                                molar volume of pure adsorbed gas i      (eqs 13, 21)
    G_i     = R T ln[V_i(p_i) p_i / (R T)]                free energy of adsorption, ideal gas     (eq 14b)
    phi_i   = x_i V_i(p_i) / [x_1 V_1(p_1) + x_2 V_2(p_2)]                                         (eqs 17, 18)
    dG      = R T (x_1 ln phi_1 + x_2 ln phi_2) + sqrt(x_1 x_2 phi_1 phi_2) A_12                   (eq 16)
    V_m     = x_1 V_1(P) + x_2 V_2(P)                     no volume change on mixing               (eq 20)
    V_m     = (R T / P) exp[(x_1 G_1 + x_2 G_2 + dG) / (R T)]                                      (eq 22b)
    n_t     = V_p / V_m,   n_i = x_i n_t                                                           (eqs 23, 24)

V_p and R T cancel, because x_1 + x_2 = 1. With a = A_12 / (R T) the equation for x_1 is

    L(x_1) = ln{P [x_1 / n_1(P) + x_2 / n_2(P)]} - x_1 ln[p_1 / n_1(p_1)] - x_2 ln[p_2 / n_2(p_2)]
             - x_1 ln phi_1 - x_2 ln phi_2 - a sqrt(x_1 x_2 phi_1 phi_2) = 0
    phi_1  = [x_1 / n_1(p_1)] / [x_1 / n_1(p_1) + x_2 / n_2(p_2)]
    1 / n_t = x_1 / n_1(P) + x_2 / n_2(P)                                                          (eq 25)

Eq 26 of the paper is L = 0 solved for A_12 at a measured mixture point. The paper takes A_12 from one such point
and keeps it constant over the composition at fixed temperature and pressure.

Properties of the equation that the paper does not state:

* For a concave pure-component isotherm L is positive at x_1 = 0 and at x_1 = 1 for every a. A root needs a positive a
  that is large enough (the paper reports A_12 / (R T) from 6 to 19). In all cases examined there are then
  two roots. They are called "lower" (smaller x_1) and "upper" here. Close to a pure gas, or for a small a,
  the equation has no root.
* The paper finds the root by trial and error and does not say which one. In its figures gas 1 is the more
  volatile gas and x_1 < y_1, which is the lower root. This module takes the branch from the calibration data:
  it fits A_12 on each branch and keeps the branch with the smaller sum of squares. A change of the order of
  the gases then changes "lower" to "upper" and gives the same loadings.
* The equation is a correlation. For two equal gases it does not give x = y (the two roots are x and 1 - x),
  and at low pressure it does not become the Henry law of the two pure gases.

Conventions that the paper does not fix:

* p_i is the partial fugacity and P is the sum of the two partial fugacities.
* The paper reads the pure-component loadings from the measured isotherms. Here each pure-component isotherm is a dual-site
  Langmuir fit to absolute loading residuals.
* A_12 / (R T) is fitted to the two loadings of the calibration states, each divided by its root-mean-square
  calibration loading. A calibration state without a root counts with the residual NO_ROOT_RESIDUAL for each
  loading. The fit fails if no calibration state has a root.
* A prediction at a state without a root is an error (ValueError).
"""
import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from ..core._solution import PureIsotherm
from ..core.models import fit_pure

IDS = {"Lee_lattice"}
BRANCHES = ("lower", "upper")
# Grid of logit(x_1) on which the sign changes of L are located.
GRID = np.linspace(-36., 36., 721)
# Scaled residual of each loading of a calibration state at which the equation has no root.
NO_ROOT_RESIDUAL = 10.
# Number of trial values of ln(A_12 / (R T)) in the fit, before the local refinement.
TRIALS = 161
NO_ROOT = "The lattice equation of Lee (eq 22) has no root at this state for this A_12."


class LeeLattice:
    """Eqs 13 to 25 of Lee (1973) for two gases. interchange is A_12 / (R T); branch selects the root."""

    def __init__(self, pure, interchange, branch="lower"):
        if len(pure) != 2:
            raise ValueError("Two pure-component isotherms are required.")
        if not math.isfinite(interchange) or interchange <= 0:
            raise ValueError("A_12 / (R T) must be positive and finite: the equation has no root otherwise.")
        if branch not in BRANCHES:
            raise ValueError("The branch is 'lower' or 'upper'.")
        self.pure, self.interchange, self.branch = tuple(pure), float(interchange), branch

    def _terms(self, f):
        """Logarithms of 1 / n_i(p_i), 1 / n_i(P) and p_i / n_i(p_i), and ln P."""
        total = float(f.sum())
        partial = np.array([gas.loading(float(p)) for gas, p in zip(self.pure, f)])
        at_total = np.array([gas.loading(total) for gas in self.pure])
        if np.any(partial <= 0) or np.any(at_total <= 0):
            raise ValueError("The pure-component loadings must be positive at the partial and at the total fugacity.")
        return -np.log(partial), -np.log(at_total), np.log(f) - np.log(partial), math.log(total)

    @staticmethod
    def _closure(z, interchange, terms, mixing_only=False):
        """L of the module docstring at logit(x_1) = z. With mixing_only, the pair (R, s) with L = R - a s."""
        log_e, log_d, log_c, log_p = terms
        logx1, logx2 = -np.logaddexp(0., -z), -np.logaddexp(0., z)
        x1, x2 = np.exp(logx1), np.exp(logx2)
        log_volume = np.logaddexp(logx1 + log_e[0], logx2 + log_e[1])
        logphi1, logphi2 = logx1 + log_e[0] - log_volume, logx2 + log_e[1] - log_volume      # eqs 17, 18
        rest = (log_p + np.logaddexp(logx1 + log_d[0], logx2 + log_d[1])                       # eqs 19 to 21
                - x1 * log_c[0] - x2 * log_c[1] - x1 * logphi1 - x2 * logphi2)                 # eqs 14b, 16
        root = np.exp(.5 * (logx1 + logx2 + logphi1 + logphi2))
        return (rest, root) if mixing_only else rest - interchange * root

    def _fraction(self, f):
        """Adsorbed mole fraction of gas 1 on the selected branch. Return None if eq 22 has no root."""
        terms = self._terms(f)
        values = self._closure(GRID, self.interchange, terms)
        negative = values < 0.
        changes = np.flatnonzero(negative[:-1] != negative[1:])
        if not len(changes):
            return None, terms
        i = changes[0] if self.branch == "lower" else changes[-1]
        z = brentq(lambda v: float(self._closure(v, self.interchange, terms)), GRID[i], GRID[i + 1],
                   xtol=1e-14, rtol=1e-14)
        return 1. / (1. + math.exp(-z)), terms

    def state(self, fugacity):
        """Loadings n (mol/kg) and adsorbed mole fractions x at the partial fugacities (bar)."""
        f = np.asarray(fugacity, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading, x = np.zeros(2), np.zeros(2)
        present = f > 0
        if not present.any():
            return {"n": loading, "x": x}
        if not present.all():
            i = int(np.argmax(present))
            loading[i], x[i] = self.pure[i].loading(float(f[i])), 1.
            return {"n": loading, "x": x}
        x1, terms = self._fraction(f)
        if x1 is None:
            raise ValueError(NO_ROOT)
        x = np.array([x1, 1. - x1])
        total = 1. / float(x @ np.exp(terms[1]))                                               # eqs 23, 25
        return {"n": total * x, "x": x}                                                        # eq 24

    def __call__(self, fugacity):
        return self.state(fugacity)["n"]


def interchange_from_point(pure, fugacity, loading):
    """A_12 / (R T) from one measured mixture point: eq 26 of the paper. Only the composition is used."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if f.shape != (2,) or q.shape != (2,) or np.any(f <= 0) or np.any(q <= 0) or not np.isfinite([*f, *q]).all():
        raise ValueError("Eq 26 needs two positive fugacities and two positive loadings.")
    model = LeeLattice(pure, 1.)
    z = math.log(q[0] / q[1])
    rest, root = model._closure(z, 0., model._terms(f), mixing_only=True)
    return float(rest / root)


def fit_model(pure_fits, calibration):
    """Fit A_12 / (R T) and the branch to the two loadings of the binary calibration states."""
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q <= 0)):
        raise ValueError("Calibration requires positive fugacities and positive loadings of both gases.")
    scale = np.sqrt(np.mean(q * q, axis=0))
    pure_fits = tuple(pure_fits)
    # Eq 26 at each calibration state gives the range of the search.
    estimates = np.array([interchange_from_point(pure_fits, state, target) for state, target in zip(f, q)])
    if not np.isfinite(estimates).all() or np.any(estimates <= 0):
        raise ValueError("Eq 26 gives no positive A_12 at a calibration state: the pure-component isotherms are not concave.")
    trials = np.linspace(math.log(.2 * estimates.min()), math.log(5. * estimates.max()), TRIALS)

    def cost(log_a, branch):
        model = LeeLattice(pure_fits, math.exp(log_a), branch)
        squares, rooted = 0., 0
        for state, target in zip(f, q):
            x1, terms = model._fraction(state)
            if x1 is None:
                squares += 2. * NO_ROOT_RESIDUAL ** 2
                continue
            x = np.array([x1, 1. - x1])
            predicted = x / float(x @ np.exp(terms[1]))
            squares += float((((predicted - target) / scale) ** 2).sum())
            rooted += 1
        return squares, rooted

    best = None
    for branch in BRANCHES:
        values = [cost(log_a, branch)[0] for log_a in trials]
        i = int(np.argmin(values))
        low, high = trials[max(i - 1, 0)], trials[min(i + 1, TRIALS - 1)]
        refined = minimize_scalar(lambda v: cost(v, branch)[0], bounds=(low, high), method="bounded",
                                  options={"xatol": 1e-12})
        log_a = refined.x if refined.fun <= values[i] else trials[i]
        squares, rooted = cost(log_a, branch)
        if rooted and (best is None or squares < best[0]):
            best = (squares, log_a, branch)
    if best is None:
        raise ValueError("No value of A_12 gives a root of the lattice equation at a calibration state.")
    return LeeLattice(pure_fits, math.exp(best[1]), best[2])


def train(workflow, pure, calibration=None):
    """Fit two dual-site Langmuir isotherms, A_12 / (R T) and the branch. Return predict(fugacities) ->
    (q1, q2, outside). The flag reports a partial or total fugacity outside the range of a pure-component isotherm."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Lee workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        if len(np.unique(f[f > 0])) < 4:
            raise ValueError("Four distinct positive fugacities are required for each pure-component isotherm.")
    fits = [fit_pure("dsl", f, q) for f, q in pure]
    model = fit_model([PureIsotherm("DSL", fit.parameters) for fit in fits], calibration)

    def predict(fugacities):
        state = model.state(fugacities)
        f = np.asarray(fugacities, dtype=float)
        total = float(f.sum())
        # The model takes the pure-component loading of each gas at its partial fugacity and at the total fugacity.
        needed = [(p,) if total == p else (p, total) for p in f]
        outside = any(p > 0 and (v < fit.f_min * (1 - 1e-10) or v > fit.f_max * (1 + 1e-10))
                      for p, values, fit in zip(f, needed, fits) for v in values)
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    predict.model = model
    return predict
