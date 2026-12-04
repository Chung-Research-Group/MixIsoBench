"""IAST with the O'Brien and Myers pure-component isotherm, solved by the FastIAS Newton iteration.

Sources:

* O'Brien and Myers, Ind. Eng. Chem. Process Des. Dev. 24, 1188 (1985), DOI 10.1021/i200031a049.
  Pure-component isotherm eq 4, reduced pressure eq 5, spreading pressure eq 6, mole fractions eq 9, total loading eq 3,
  slope of the spreading pressure eq 22, rule for a positive step eqs 23 and 24, convergence test eq 25,
  Henry constant eq 29 and starting values eqs 32 and 33.
* O'Brien and Myers, Ind. Eng. Chem. Res. 27, 2085 (1988), DOI 10.1021/ie00083a021.
  Equations with the last gas as reference eq 28, closure for given partial pressures eqs 32 and 33,
  solution of the linear system eqs 30 and 31, slope of the isotherm eq 38.
* Moon and Tien, Ind. Eng. Chem. Res. 26, 2042 (1987), DOI 10.1021/ie00070a019, solve the same equations
  with the spreading pressure as the single unknown. The tests use their sample results (Table III).
* The pure-component isotherm is from O'Brien and Myers, J. Chem. Soc., Faraday Trans. 1 80, 1467 (1984),
  DOI 10.1039/F19848001467. This module takes it as printed in eq 4 of the 1985 paper.

Pure-component isotherm (eq 4), with eta = K f:

    n = m [eta / (1 + eta) + sigma**2 eta (1 - eta) / (2 (1 + eta)**3)]

Spreading pressure (eq 6), psi = pi A / (R T) in the unit of the loading:

    psi = m [ln(1 + eta) + sigma**2 eta / (2 (1 + eta)**2)]

FastIAS for given partial fugacities f_i (the 1988 paper calls this case 1). The unknowns are the reduced
pure-component fugacities eta_i = K_i f_i0 at the spreading pressure of the mixture:

    g_i = psi_i(eta_i) - psi_N(eta_N) = 0  for i < N       (1988 eq 28)
    g_N = sum_i K_i f_i / eta_i - 1 = 0                    (1985 eq 15, 1988 eq 32)

For two gases the 1985 equations (eqs 14 and 15) and the 1988 equations are the same system.
After convergence x_i = K_i f_i / eta_i (eq 9), 1 / n_t = sum_i x_i / n_i(eta_i) (eq 3) and q_i = n_t x_i.

Limit of the iteration. The unknown is eta itself, as in the papers. Equal spreading pressure can need an
eta above the largest double when the capacities differ much and the adsorbent is near saturation. The
iteration then gives a ValueError. The pure-component fugacity of such a state is far above any pure-component data.

Monotone range. With c = eta / (1 + eta)**2, which is in (0, 1/4], eta times eq 38 of the 1988 paper is

    dn / d ln f = m c [1 + (sigma**2 / 2) (1 - 6 c)]

The smallest value of the bracket is 1 - sigma**2 / 4 at eta = 1. The isotherm increases for all fugacities
if and only if 0 <= sigma**2 <= 4 (sigma <= 2). At sigma**2 = 4 the slope is zero only at eta = 1. For a
larger sigma the loading decreases in an interval around eta = 1. The class and the fit keep sigma**2 in [0, 4].
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit

IDS = {"IAST_OM"}
# Largest variance sigma**2 for which eq 4 does not decrease with fugacity (see the module docstring).
MONOTONE_VARIANCE = 4.
# Convergence limit of eq 25 of the 1985 paper. The 1988 paper also uses 1e-5 to compare computing times.
TOLERANCE = 1e-10
# The papers report about five iterations and give no limit. This limit stops a failed iteration.
MAX_ITERATIONS = 200


@dataclass(frozen=True)
class OBrienMyers:
    """n = m [eta / (1 + eta) + sigma**2 eta (1 - eta) / (2 (1 + eta)**3)], eta = K f (eq 4 of the 1985 paper).

    m is the saturation capacity (mol/kg), K the affinity (1/bar) and variance = sigma**2 the dimensionless
    variance of the distribution of adsorption energy. The papers tabulate sigma. variance = 0 is the
    Langmuir isotherm. The Henry constant is m K (1 + sigma**2 / 2) (eq 29).
    """

    capacity: float
    affinity: float
    variance: float

    def __post_init__(self):
        if (not all(math.isfinite(p) for p in (self.capacity, self.affinity, self.variance))
                or self.capacity <= 0 or self.affinity <= 0 or not 0 <= self.variance <= MONOTONE_VARIANCE):
            raise ValueError("The O'Brien and Myers isotherm requires m > 0, K > 0 and 0 <= sigma**2 <= 4, "
                             "all finite. A larger sigma gives a loading that decreases with fugacity.")

    @property
    def sigma(self):
        return math.sqrt(self.variance)

    @property
    def henry(self):
        """Limit of n / f at zero fugacity (eq 29), mol/kg/bar."""
        return self.capacity * self.affinity * (1. + .5 * self.variance)

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity (eqs 4, 38, 6)."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        u, m, half = logf + math.log(self.affinity), self.capacity, .5 * self.variance
        # theta = eta / (1 + eta) and curve = eta / (1 + eta)**2. (1 - eta) / (1 + eta) = 1 - 2 theta.
        theta = float(expit(u))
        curve = theta * float(expit(-u))
        return (m * (theta + half * curve * (1. - 2. * theta)),
                m * curve * (1. + half * (1. - 6. * curve)),
                m * (float(np.logaddexp(0., u)) + half * curve))

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        with np.errstate(divide="ignore"):
            u = np.log(f) + math.log(self.affinity)
        theta = expit(u)
        q = self.capacity * (theta + .5 * self.variance * theta * expit(-u) * (1. - 2. * theta))
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_obrien_myers(fugacity, loading):
    """Fit one pure-component isotherm to absolute loading residuals at one temperature, with sigma**2 in [0, 4].

    The papers do not give a fit rule. They fit eq 4 to the pure-component data and tabulate m, K and sigma.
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

    def residual(v):
        log_m, log_k, variance = v
        theta = expit(u + log_k)
        return math.exp(log_m) * (theta + .5 * variance * theta * expit(-u - log_k) * (1. - 2. * theta)) - target

    bounds = ([-2., -12., 0.], [12., 30., MONOTONE_VARIANCE])
    best = None
    for variance in (0.2, 1.5, 3.5):
        for log_k in (-3., 0., 2., 5.):
            result = least_squares(residual, [0.3, log_k, variance], bounds=bounds, x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=800)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The O'Brien and Myers pure-component fit did not converge.")
    log_m, log_k, variance = best.x
    return OBrienMyers(float(math.exp(log_m) * q_scale), float(math.exp(log_k) / f_scale),
                       float(min(max(variance, 0.), MONOTONE_VARIANCE)))


def _spreading(eta, capacity, half):
    """psi (eq 6), d psi / d eta (eq 22) and the pure-component loading eta d psi / d eta (eq 4) at reduced fugacities."""
    vacant = 1. / (1. + eta)
    slope = capacity * vacant * (1. + half * (1. - eta) * vacant * vacant)
    return capacity * (np.log1p(eta) + half * eta * vacant * vacant), slope, eta * slope


def fastias_state(pure, fugacity, tolerance=TOLERANCE, max_iterations=MAX_ITERATIONS):
    """Solve the IAST equations of N gases at given partial fugacities with the FastIAS Newton iteration.

    pure is a sequence of OBrienMyers objects and fugacity the partial fugacities in the unit of 1 / K.
    Returns the loadings n, the adsorbed mole fractions x, the pure-component fugacities P0 at the spreading pressure
    of the mixture, the spreading pressure psi and the number of Newton iterations.
    """
    pure = tuple(pure)
    f = np.asarray(fugacity, dtype=float)
    if f.shape != (len(pure),) or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Provide one finite, nonnegative fugacity for each gas.")
    loading, x, reference = np.zeros(len(pure)), np.zeros(len(pure)), np.full(len(pure), np.nan)
    present = np.flatnonzero(f)
    if len(present) < 2:
        # Vacuum or one gas. The mixture equations reduce to the pure-component isotherm.
        psi, iterations = 0., 0
        for i in present:
            loading[i], _, psi = pure[i].evaluate_log(math.log(f[i]))
            x[i], reference[i] = 1., f[i]
        return {"n": loading, "x": x, "P0": reference, "psi": psi, "iterations": iterations}
    capacity = np.array([pure[i].capacity for i in present])
    affinity = np.array([pure[i].affinity for i in present])
    half = np.array([.5 * pure[i].variance for i in present])
    reduced = affinity * f[present]                                     # K_i P y_i
    # Starting values from the limit of low pressure: n_t = sum B_j f_j and eta_i = K_i n_t / B_i
    # with B_i = m_i K_i (1 + sigma_i**2 / 2) (1985 eqs 29, 32 and 33; 1988 eqs 45, 47 and 48).
    eta = float(np.sum(capacity * (1. + half) * reduced)) / (capacity * (1. + half))
    for iterations in range(1, max_iterations + 1):  # noqa: B007 (the count is returned after the loop)
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            psi, slope, _ = _spreading(eta, capacity, half)
            equal = psi[:-1] - psi[-1]                                  # g_i, 1988 eq 28
            balance = float(np.sum(reduced / eta)) - 1.                 # g_N, 1988 eq 32
            # Jacobian: diagonal slope_i, last column -slope_N, last row -K_i f_i / eta_i**2 (1988 eq 33).
            row = -reduced / eta / eta
            ratio = row[:-1] / slope[:-1]
            # Elimination of the last row and back substitution (1988 eqs 30 and 31) for the step delta.
            pivot = row[-1] + slope[-1] * float(np.sum(ratio))
            last = (-balance + float(ratio @ equal)) / pivot
            delta = np.append((-equal + slope[-1] * last) / slope[:-1], last)
            trial = eta + delta
        if not np.isfinite(trial).all():
            # Equal spreading pressure needs a reduced pure-component fugacity above the largest double. This occurs
            # for a large ratio of the capacities near saturation, far outside the range of any pure-component data.
            raise ValueError("FastIAS cannot represent this state: a reduced pure-component fugacity K f0 exceeds "
                             "the range of double precision.")
        # A step to a value that is not positive is replaced by half of the old value (1985 eqs 23 and 24).
        eta = np.where(trial > 0, trial, .5 * eta)
        if float(np.sum(np.abs(delta / eta))) < tolerance:              # 1985 eq 25
            break
    else:
        raise ValueError(f"FastIAS did not converge in {max_iterations} iterations.")
    psi, _, pure_loading = _spreading(eta, capacity, half)
    fraction = reduced / eta                                            # eq 9
    total = 1. / float(np.sum(fraction / pure_loading))                 # eq 3
    loading[present], x[present], reference[present] = total * fraction, fraction, eta / affinity
    return {"n": loading, "x": x, "P0": reference, "psi": float(psi.mean()), "iterations": iterations}


def train(workflow, pure, calibration=None):
    """Fit both gases and return the FastIAS prediction. The flag reports a pure reference fugacity outside
    the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown FastIAS workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    isotherms = [fit_obrien_myers(f, q) for f, q in pure]
    bounds = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        bounds.append((f[f > 0].min(), f.max()))

    def predict(fugacities):
        state = fastias_state(isotherms, fugacities)
        outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                      for v, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
