"""IAST with the Gibbs integral started at the working pressure and one constant from binary data.

Source: Gamba, Rota, Storti, Carra and Morbidelli, AIChE J. 35, 959 (1989), DOI 10.1002/aic.690350609.
The code uses the "modified IAST" of the paper: eqs 1, 3, 4, 5 with activity coefficients of one, eq 9 in the
place of eq 2, and the Langmuir isotherm of eq 11.

Equations of the paper for two gases at the total pressure P. psi_i* is the reduced spreading pressure of pure
gas i at the pressure P, Delta psi_2* = psi_2* - psi_1* is the constant of the pair, and Delta psi = psi - psi_1*
is the unknown:

    f_i = f_i0 x_i,   x_1 + x_2 = 1                                             (eqs 1 and 3)
    Delta psi                = integral of q_1 d ln f from P to f_10            (eq 9, gas 1)
    Delta psi - Delta psi_2* = integral of q_2 d ln f from P to f_20            (eq 9, gas 2)
    1 / q_t = x_1 / q_1(f_10) + x_2 / q_2(f_20),   q_i = x_i q_t                (eqs 4 and 5)

The pure-component isotherms are needed only between P and f_i0, not down to zero pressure. Delta psi_2* is fitted to
binary data (the paper also gives the integral of eq 15 over binary data at constant P for it).

Form of the code. With psi_i(f) the integral of the fitted pure-component isotherm from zero, eq 9 is

    psi_2(f_20) = psi_1(f_10) + delta,    delta = psi_2(P) - psi_1(P) - Delta psi_2*

so the model is IAST with a constant offset delta between the spreading pressures of the two fitted isotherms.
delta = 0 is the classic IAST. The offset is the error of the fitted isotherms in the integral below P.

Range of validity. The paper defines and fits Delta psi_2* at one total pressure. For calibration and prediction
at that pressure this module is the model of the paper. At another total pressure the constant of the paper
changes, because psi_i* is the integral of the true isotherm to that pressure:

    d(Delta psi_2*)/d ln P = q_2(P) - q_1(P)

The paper does not print this relation. It follows from the definition of psi_i*, and it means that the offset
delta does not change with the pressure as long as the fitted isotherms are correct between the two pressures.
The module therefore keeps delta constant. This is an extension of the paper. The prediction flag is set when
the total fugacity of a state is outside the range of the total fugacities of the calibration states. The
model has no Henry limit for delta not equal to zero, and it is not for low coverage.

Conventions:

* Pure-component isotherm: Langmuir (eq 11), fitted to absolute loading residuals. The paper fits each pure-component isotherm only
  from about half of the saturation load upward (Tables 1 and 2). Here the fit uses the points with a loading of
  at least FIT_FRACTION of the largest measured loading, if four or more distinct fugacities remain, and all
  points otherwise.
* The fit of delta minimises the residuals of both loadings, each divided by its root-mean-square calibration
  loading. The paper minimises the sum of squares of the loading residuals.
* Gas 1 of the input is the reference gas (Delta psi_1* = 0). The prediction does not depend on this choice.
"""
import math

import numpy as np

from ..core._solution import IASTModel, PureIsotherm
from .activity import _best_fit
from ..core.models import fit_pure

IDS = {"IAST_modified_Gamba"}
# Lower limit of the pure-component loadings used in the Langmuir fit, as a fraction of the largest measured loading.
FIT_FRACTION = 0.5
# Relative tolerance for "the same total fugacity as a calibration state".
PRESSURE_TOLERANCE = 1e-6


class _Offset:
    """A pure-component isotherm whose spreading pressure is counted from a constant."""

    def __init__(self, pure, offset):
        self.pure, self.offset = pure, offset

    def evaluate_log(self, logf):
        loading, slope, potential = self.pure.evaluate_log(logf)
        return loading, slope, potential - self.offset


class ModifiedIAST:
    """Eq 9 of Gamba et al. (1989) for two gases: psi_2(f_20) = psi_1(f_10) + offset (mol/kg)."""

    def __init__(self, pure, offset):
        if len(pure) != 2:
            raise ValueError("Two pure-component isotherms are required.")
        if not math.isfinite(offset):
            raise ValueError("The offset of the spreading pressures must be finite (mol/kg).")
        self.pure, self.offset = tuple(pure), float(offset)
        self._model = IASTModel([self.pure[0], _Offset(self.pure[1], self.offset)])

    @classmethod
    def from_delta_psi_star(cls, pure, delta_psi_star, pressure):
        """Build the model from the constant of the paper, Delta psi_2* = psi_2* - psi_1*, at the total pressure."""
        if not math.isfinite(delta_psi_star) or not math.isfinite(pressure) or pressure <= 0:
            raise ValueError("Supply a finite Delta psi_2* and a positive total pressure.")
        log_p = math.log(pressure)
        return cls(pure, pure[1].evaluate_log(log_p)[2] - pure[0].evaluate_log(log_p)[2] - delta_psi_star)

    def delta_psi_star(self, pressure):
        """Delta psi_2* of the paper (mol/kg) at a total pressure (bar)."""
        if not math.isfinite(pressure) or pressure <= 0:
            raise ValueError("The total pressure must be positive and finite.")
        log_p = math.log(pressure)
        return self.pure[1].evaluate_log(log_p)[2] - self.pure[0].evaluate_log(log_p)[2] - self.offset

    def state(self, fugacity):
        """Loadings n (mol/kg), adsorbed mole fractions x and pure reference fugacities P0 (bar)."""
        state = self._model.state(fugacity)
        return {"n": state["n"], "x": state["x"], "P0": state["P0"]}

    def __call__(self, fugacity):
        return self.state(fugacity)["n"]


def fit_model(pure_fits, calibration):
    """Fit the offset to the two loadings of the binary calibration states at one temperature.

    calibration is (fugacities, loadings), two arrays of shape (states, 2) in bar and mol/kg. The fitted
    variable is the offset divided by the mean total loading of the calibration states.
    """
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
    unit = float(q.sum(axis=1).mean())

    def residual(v):
        try:
            model = ModifiedIAST(pure_fits, v[0] * unit)
            return ((np.array([model(state) for state in f]) - q) / scale).ravel()
        except (ValueError, OverflowError, FloatingPointError):
            return np.full(q.size, 1.e5)

    starts = [(0.,), (-1.,), (1.,), (-5.,), (5.,)]
    return ModifiedIAST(pure_fits, _best_fit(residual, starts, [[-40.], [40.]])[0] * unit)


def fit_langmuir_upper_range(fugacity, loading):
    """Fit the Langmuir isotherm (eq 11) to the upper part of one pure-component isotherm. See the module docstring."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    upper = q >= FIT_FRACTION * q.max()
    if len(np.unique(f[upper])) >= 4:
        f, q = f[upper], q[upper]
    return fit_pure("langmuir", f, q)


def train(workflow, pure, calibration=None):
    """Fit two Langmuir isotherms and the offset. Return predict(fugacities) -> (q1, q2, outside).

    The flag reports a pure reference fugacity outside the fitted range of its isotherm, or a total fugacity
    outside the range of the calibration states.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown modified IAST workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_langmuir_upper_range(f, q) for f, q in pure]
    model = fit_model([PureIsotherm("L", fit.parameters) for fit in fits], calibration)
    total = np.asarray(calibration[0], dtype=float).sum(axis=1)
    low, high = total.min() * (1 - PRESSURE_TOLERANCE), total.max() * (1 + PRESSURE_TOLERANCE)

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(p > 0 and (p < fit.f_min * (1 - 1e-10) or p > fit.f_max * (1 + 1e-10))
                      for p, fit in zip(state["P0"], fits))
        pressure = float(np.sum(fugacities))
        return float(state["n"][0]), float(state["n"][1]), bool(outside or not low <= pressure <= high)

    predict.model = model
    return predict
