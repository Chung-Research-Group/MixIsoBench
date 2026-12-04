"""IAST with the pure-component isotherm of the vacancy solution model, the combination that Kaul tested.

Kaul, Ind. Eng. Chem. Process Des. Dev. 23, 711 (1984), DOI 10.1021/i200027a014. The paper compares two known
mixture models. Its "IASM" calculation uses the ideal adsorbed solution equations (eqs 5 to 8) and takes the
spreading pressure of each gas (eq 7) from the pure-component isotherm of the vacancy solution model (eq 4):

    f = [n_inf / b * theta / (1 - theta)] * [L_1v (1 - (1 - L_v1) theta) / (L_1v + (1 - L_1v) theta)]
        * exp[-L_v1 (1 - L_v1) theta / (1 - (1 - L_v1) theta) - (1 - L_1v) theta / (L_1v + (1 - L_1v) theta)]

theta = n / n_inf, n_inf is the capacity (mol/kg), b the Henry constant (mol/kg/bar) and L_1v, L_v1 are the
Wilson parameters of the gas with the vacancy. Eq 4 is the isotherm of Suwanayuen and Danner (1980).

IAST (eqs 5 to 8): f_i = x_i f_i0(psi), psi_1 = psi_2 with psi_i = integral of n_i d ln f from zero to f_i0.
Kaul does not print the equation of the total loading. This module uses the equation of Myers and Prausnitz,
1 / n = sum of x_i / n_i(f_i0), which _solution.IASTModel solves.

The integral of eq 7 for eq 4 has a closed form (derived for this module and tested against a quadrature):

    psi = n_inf [-ln(1 - theta) + ln(1 - (1 - L_v1) theta) - L_v1 theta / (1 - (1 - L_v1) theta)
                 + L_1v theta / (L_1v + (1 - L_1v) theta)]

The other mixture model of the paper, the vacancy solution model with unit Wilson parameters between the gases
(eqs 9 to 12), is the registered workflow VST_Wilson_original.
"""
import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from ..lattice import vacancy
from ..core._solution import IASTModel

IDS = {"IAST_VSM"}
# Convention that the paper does not fix: the pure-component fit is the fit of vacancy.train for VST_Wilson_original
# (each gas alone, loading residuals, at least four distinct positive fugacities, Wilson parameters between
# exp(-4) and exp(4)). The two workflows then differ only in the mixture equations, as in the comparison of
# the paper.
# IAST needs a pure-component isotherm that increases with the fugacity. The Wilson equation has no phase instability,
# so eq 4 increases with theta for all positive Wilson parameters (a test scans the range of the fit).
_GRID = expit(np.linspace(-40., 40., 2001))


def _correction(theta, lambda_1v, lambda_v1):
    """ln(f b / n_inf) - ln(theta / (1 - theta)) of eq 4 and its derivative with respect to theta."""
    a, c = 1. - lambda_v1, 1. - lambda_1v
    vacancy_term, gas_term = 1. - a * theta, lambda_1v + c * theta
    value = (math.log(lambda_1v) + np.log(vacancy_term) - np.log(gas_term)
             - lambda_v1 * a * theta / vacancy_term - c * theta / gas_term)
    slope = (-a / vacancy_term - c / gas_term - lambda_v1 * a / vacancy_term ** 2 - c * lambda_1v / gas_term ** 2)
    return value, slope


@dataclass(frozen=True)
class VacancyIsotherm:
    """Pure-component isotherm of eq 4: capacity n_inf (mol/kg), henry b (mol/kg/bar), Wilson parameters L_1v and L_v1."""

    capacity: float
    henry: float
    lambda_1v: float
    lambda_v1: float

    def __post_init__(self):
        values = (self.capacity, self.henry, self.lambda_1v, self.lambda_v1)
        if not all(math.isfinite(v) and v > 0 for v in values):
            raise ValueError("The vacancy solution isotherm requires four positive, finite parameters.")
        # Bound of the correction term: the root of eq 4 in logit(theta) is inside target +/- reach.
        value = _correction(_GRID, self.lambda_1v, self.lambda_v1)[0]
        object.__setattr__(self, "_reach", float(np.abs(value).max()) + 2.)

    def log_fugacity(self, theta):
        """ln f (bar) of eq 4 at the coverage theta."""
        theta = np.asarray(theta, dtype=float)
        return (math.log(self.capacity / self.henry) + np.log(theta) - np.log1p(-theta)
                + _correction(theta, self.lambda_1v, self.lambda_v1)[0])

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity (eq 7)."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        target = logf - math.log(self.capacity / self.henry)

        def miss(u):
            return u + _correction(float(expit(u)), self.lambda_1v, self.lambda_v1)[0] - target

        u = brentq(miss, target - self._reach, target + self._reach, xtol=1e-13, rtol=8.9e-16, maxiter=200)
        theta, empty = float(expit(u)), float(expit(-u))
        value, slope = _correction(theta, self.lambda_1v, self.lambda_v1)
        rate = 1. + theta * empty * slope
        u -= (u + value - target) / rate
        theta, empty = float(expit(u)), float(expit(-u))
        slope = _correction(theta, self.lambda_1v, self.lambda_v1)[1]
        a, c = 1. - self.lambda_v1, 1. - self.lambda_1v
        potential = (float(np.logaddexp(0., u)) + math.log1p(-a * theta) - self.lambda_v1 * theta / (1. - a * theta)
                     + self.lambda_1v * theta / (self.lambda_1v + c * theta))
        return (self.capacity * theta, self.capacity * theta * empty / (1. + theta * empty * slope),
                self.capacity * potential)

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        q = np.array([self.evaluate_log(math.log(v))[0] if v > 0 else 0. for v in f.ravel()]).reshape(f.shape)
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_vacancy_pair(pure):
    """Fit eq 4 to each pure-component isotherm at one temperature. Return the two isotherms and their fugacity ranges."""
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fitted = vacancy.train("VST_Wilson_original", pure)
    return [VacancyIsotherm(*(float(v) for v in row)) for row in fitted.parameters], fitted.fit_ranges_bar


def train(workflow, pure, calibration=None):
    """Train IAST with vacancy solution pure-component fits. The flag reports a pure reference fugacity outside the fit."""
    if workflow not in IDS:
        raise ValueError(f"Unknown workflow {workflow!r}.")
    gases, bounds = fit_vacancy_pair(pure)
    model = IASTModel(gases)

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                      for v, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
