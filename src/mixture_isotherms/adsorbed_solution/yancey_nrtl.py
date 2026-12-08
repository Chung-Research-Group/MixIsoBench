"""Binary RAST with the modified NRTL activities of Yancey et al. (2022).

Equations 35–37 and Supporting Equations S89–S92 in
https://doi.org/10.1021/acs.langmuir.2c01491. Fugacity is in bar, loading
and reduced spreading pressure in mol/kg, and B in kg/mol.
"""
import math

import numpy as np
from scipy.optimize import least_squares

from ..core._solution import DampedWilsonRAST, IASTModel, PureIsotherm
from ..core.models import fit_pure


class DampedNRTLRAST(DampedWilsonRAST):
    """Modified NRTL with parameters [tau12, tau21, B] and symmetric alpha."""

    def __init__(self, pure, parameters, *, alpha=0.2):
        self.parameters = np.asarray(parameters, dtype=float).copy()
        self.alpha = float(alpha)
        if (self.parameters.shape != (3,) or not np.isfinite(self.parameters).all()
                or self.parameters[2] < 0 or not math.isfinite(self.alpha) or self.alpha < 0):
            raise ValueError("Expected finite tau12, tau21, B >= 0 and alpha >= 0.")
        self.parameters.setflags(write=False)
        with np.errstate(over="ignore", under="ignore"):
            self._G = np.exp(-self.alpha * self.parameters[:2])
        if not np.isfinite(self._G).all() or np.any(self._G == 0):
            raise ValueError("NRTL interaction factors outside numerical range.")
        self._G.setflags(write=False)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)
        self.metadata = {
            "construction": "RAST with spreading-pressure-damped NRTL activity coefficients",
            "source": "10.1021/acs.langmuir.2c01491, Eq. 35–37, SI S89–S92",
            "parameter_order": ["tau12", "tau21", "B"],
            "parameters": self.parameters.tolist(), "alpha": self.alpha,
            "B_units": "kg/mol", "analytical_reciprocal": True,
        }

    def _ideal_limit(self):
        return self.parameters[2] == 0 or np.all(self.parameters[:2] == 0)

    def _liquid_activity(self, x):
        x1, x2 = x
        tau12, tau21 = self.parameters[:2]
        G12, G21 = self._G
        den1 = x1 + x2 * G21
        den2 = x2 + x1 * G12
        L1 = x2*x2 * (tau21*(G21/den1)**2 + tau12*G12/den2**2)
        L2 = x1*x1 * (tau12*(G12/den2)**2 + tau21*G21/den1**2)
        excess = x1*x2 * (tau21*G21/den1 + tau12*G12/den2)
        second = -2 * (tau21*G21**2/den1**3 + tau12*G12**2/den2**3)
        return np.array([L1, L2]), excess, 1 + x1*x2*second


def fit_parameters(pure, calibration, *, alpha=0.2):
    """Calibrate against both component loadings at one temperature.

    Fits tau12, tau21 and B with alpha held fixed. The paper estimated
    activities from a measured composition series and fitted those instead.
    """
    if calibration is None:
        raise ValueError("Modified NRTL requires binary calibration data.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or q.shape != f.shape
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f <= 0) or np.any(q < 0) or len(np.unique(f, axis=0)) < 2):
        raise ValueError("Supply both component loadings at two or more distinct binary states.")
    scale = np.sqrt(np.mean(q*q, axis=0))
    if np.any(scale <= 0):
        raise ValueError("Both components require a positive calibration loading.")
    pure = tuple(pure)
    ideal = IASTModel(pure)
    loading_scale = q.sum(axis=1).mean()

    def make_model(v):
        model = DampedNRTLRAST(pure, [v[0], v[1], math.exp(v[2])/loading_scale], alpha=alpha)
        model.ideal = ideal
        return model

    def residual(v):
        try:
            model = make_model(v)
            predicted = np.array([model(fugacity) for fugacity in f])
            return ((predicted - q) / scale).ravel()
        except (ValueError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
            return np.full(q.size, 1.e5)

    # Keep the lowest cost of all starts, including a start that stops at the evaluation limit.
    # Keeping only converged starts made the result depend on whether the best start converged within
    # the limit, which rounding differences (for example the order of the calibration rows) decide.
    best = None
    for initial in ((0., 0., 0.), (-3., 1., -1.), (1., -3., -1.),
                    (-6., 3., -4.), (3., -6., -4.)):
        opt = least_squares(residual, initial, bounds=([-20, -20, -12], [20, 20, 8]),
                            ftol=1e-8, xtol=1e-8, gtol=1e-8, max_nfev=1000)
        if np.max(np.abs(opt.fun)) < 1e4 and (best is None or opt.cost < best.cost):
            best = opt
            if best.cost < 1.e-20:
                break
    if best is None:
        raise ValueError("Modified NRTL regression failed at every starting point.")
    return make_model(best.x)


def train(pure, calibration=None, *, alpha=0.2):
    """Fit two DSL pure-component isotherms and return a (q1, q2, extrapolated) predictor."""
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    pure_fits = [fit_pure("dsl", f, q) for f, q in pure]
    fits = [PureIsotherm("DSL", p.parameters) for p in pure_fits]
    model = fit_parameters(fits, calibration, alpha=alpha)
    bounds = [(p.f_min, p.f_max) for p in pure_fits]

    def predict(partial_fugacities):
        state = model.state(partial_fugacities)
        outside = any(p0 > 0 and (p0 < lo*(1-1e-10) or p0 > hi*(1+1e-10))
                      for p0, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
