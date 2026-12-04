"""Real adsorbed solution theory with the Hildebrand activity coefficient model and a spreading-pressure factor.

Source: Gamba, Rota, Storti, Carra and Morbidelli, AIChE J. 35, 959 (1989), DOI 10.1002/aic.690350609.
The code uses the "classic RAST" of the paper: eqs 1 to 5 with the activity coefficients of eqs 6 to 8.

Equations for two gases. f_i is the partial fugacity (bar), f_i0 the fugacity of pure gas i at the reduced
spreading pressure psi of the mixture (mol/kg), q_i0 = q_i(f_i0) the pure-component loading there (mol/kg):

    f_i = f_i0 gamma_i x_i                                   (eq 1)
    psi = integral of q_i d ln f from zero to f_i0           (eq 2, the same psi for both gases)
    x_1 + x_2 = 1                                            (eq 3)
    Phi_i = (x_i / q_i0) / (x_1 / q_10 + x_2 / q_20)         (eq 7)
    ln gamma_1 = (1 - exp(-C psi)) A Phi_2**2 / q_10         (eqs 6 and 8 written for two gases)
    ln gamma_2 = (1 - exp(-C psi)) A Phi_1**2 / q_20
    1 / q_t = x_1 / q_10 + x_2 / q_20 + sum_i x_i d(ln gamma_i)/d(psi),   q_i = x_i q_t    (eqs 4 and 5)

A = A_12 (mol/kg) and C = C_12 (kg/mol) are the two constants of the pair. They are fitted to binary data.

Reading of eq 5. The paper does not print the derivative of ln gamma_i. Its Table 10 is reproduced to all printed
digits only if the derivative acts on the factor 1 - exp(-C psi) alone, with q_i0 and Phi_i held constant:

    sum_i x_i d(ln gamma_i)/d(psi) = C exp(-C psi) A Phi_1 Phi_2 (x_1 / q_10 + x_2 / q_20)

This is the default here (excess_loading="factor") and it is the form of the workflow. With this reading the
loadings do not obey dq_1/dln f_2 = dq_2/dln f_1 exactly. The strict derivative at constant composition also has
the terms from q_i0(psi) in eqs 7 and 8. It is available as excess_loading="full" and it obeys the relation.

Low coverage. The model is not ideal at low coverage. For psi -> 0 the pure-component loadings q_i0 tend to psi, so
(1 - exp(-C psi)) / q_i0 tends to C and ln gamma_1 tends to C A x_2**2. The mixture then has no Henry limit
with the Henry constants of the pure gases, unless A is zero. This follows from eq 8 as printed.

Conventions that the paper does not fix:

* The paper uses Langmuir or Toth pure-component isotherms. This workflow uses the dual-site Langmuir fit of the other RAST
  workflows of the package. The class accepts any pure-component isotherm object with evaluate_log.
* The fit minimises the residuals of both loadings, each divided by its root-mean-square calibration loading.
  The paper minimises the sum of squares of the loading residuals.
* The solver starts from the ideal solution. It does not test for a second solution or for a split of the
  adsorbed phase, which a large positive A can cause.
"""
import math

import numpy as np
from scipy.optimize import root

from ..core._solution import IASTModel, PureIsotherm
from .activity import _best_fit
from ..core.models import fit_pure

IDS = {"RAST_Hildebrand"}
# Largest residual of the equilibrium equations, in ln(fugacity), that counts as a solution.
TOLERANCE = 1e-9
# Numbers of steps in the interaction strength, tried in this order until the equations converge.
CONTINUATION = (1, 4, 16)


class HildebrandRAST:
    """Binary RAST of Gamba et al. (1989), eqs 1 to 8. strength is A_12 (mol/kg), decay is C_12 (kg/mol)."""

    def __init__(self, pure, strength, decay, excess_loading="factor", ideal=None):
        if len(pure) != 2:
            raise ValueError("Two pure-component isotherms are required.")
        if not math.isfinite(strength) or not math.isfinite(decay) or decay <= 0:
            raise ValueError("The Hildebrand model requires a finite A_12 and a positive, finite C_12.")
        if excess_loading not in ("factor", "full"):
            raise ValueError("excess_loading is 'factor' (reading of the paper) or 'full'.")
        self.pure = tuple(pure)
        self.strength, self.decay, self.excess_loading = float(strength), float(decay), excess_loading
        self.ideal = IASTModel(self.pure) if ideal is None else ideal

    def _activity(self, x, pure_loading, psi, scale=1.):
        """ln gamma_i of eqs 6 to 8 for two gases, at the pure-component loadings and the spreading pressure given."""
        volume = 1. / pure_loading
        fraction = x * volume / float(x @ volume)                                  # eq 7
        damping = -math.expm1(-self.decay * psi)
        return scale * damping * self.strength * fraction[::-1] ** 2 * volume      # eqs 6 and 8

    def _residual(self, u, logf, scale):
        """Eqs 1 to 3 in the unknowns (ln f_10, ln f_20, logit x_1)."""
        values = np.array([gas.evaluate_log(v) for gas, v in zip(self.pure, u[:2])])
        pure_loading, _, potential = values.T
        if not np.isfinite(values).all() or np.any(pure_loading <= 0) or np.any(potential <= 0):
            raise ValueError("A pure reference state of the Hildebrand RAST is outside the numerical range.")
        logx = np.array([-np.logaddexp(0., -u[2]), -np.logaddexp(0., u[2])])
        log_gamma = self._activity(np.exp(logx), pure_loading, .5 * potential.sum(), scale)
        return np.array([math.log(potential[0] / potential[1]), *(logf - u[:2] - log_gamma - logx)])

    def _solve(self, logf, start):
        for steps in CONTINUATION:
            u = start
            for step in range(1, steps + 1):
                scale = step / steps
                try:
                    solution = root(self._residual, u, args=(logf, scale), method="hybr", options={"xtol": 1e-13})
                    miss = np.abs(self._residual(solution.x, logf, scale)).max()
                except (ValueError, OverflowError, FloatingPointError):
                    break
                if not miss < TOLERANCE:
                    break
                u = solution.x
            else:
                return u
        raise ValueError("The Hildebrand RAST equations did not converge at this state.")

    def state(self, fugacity):
        """Loadings n (mol/kg), adsorbed mole fractions x, pure reference fugacities P0 (bar), psi (mol/kg)
        and ln gamma at the partial fugacities (bar)."""
        ideal = self.ideal.state(fugacity)
        f = np.asarray(fugacity, dtype=float)
        if np.count_nonzero(f) < 2 or self.strength == 0.:
            return {"n": ideal["n"], "x": ideal["x"], "P0": ideal["P0"], "psi": ideal["psi"],
                    "log_gamma": np.zeros(2), "inverse_total_loading_excess": 0.}
        with np.errstate(divide="ignore"):
            start = np.array([*np.log(ideal["P0"]), np.log(ideal["x"][0]) - np.log(ideal["x"][1])])
        if not np.isfinite(start).all():
            raise ValueError("The composition of the ideal solution is outside the numerical range.")
        u = self._solve(np.log(f), start)
        values = np.array([gas.evaluate_log(v) for gas, v in zip(self.pure, u[:2])])
        pure_loading, slope, potential = values.T
        psi = float(.5 * potential.sum())
        x = np.exp([-np.logaddexp(0., -u[2]), -np.logaddexp(0., u[2])])
        volume = 1. / pure_loading
        mean_volume = float(x @ volume)
        decay = math.exp(-self.decay * psi)
        # h = Phi_1 Phi_2 (x_1 / q_10 + x_2 / q_20), so that the excess function is (1 - exp(-C psi)) A h.
        h = x[0] * x[1] * volume[0] * volume[1] / mean_volume
        excess = self.decay * decay * self.strength * h                # derivative of the factor alone
        if self.excess_loading == "full":
            # d(1 / q_i0)/d(psi) = -slope_i / q_i0**3, because d(psi)/d(ln f) = q_i0.
            d_volume = -slope / pure_loading ** 3
            d_h = x[0] * x[1] * (x[1] * volume[1] ** 2 * d_volume[0]
                                 + x[0] * volume[0] ** 2 * d_volume[1]) / mean_volume ** 2
            excess += (1. - decay) * self.strength * d_h
        inverse = mean_volume + excess                                 # eq 5
        if not math.isfinite(inverse) or inverse <= 0:
            raise ValueError("The Hildebrand RAST gives a total loading that is not positive at this state.")
        return {"n": x / inverse, "x": x, "P0": np.exp(u[:2]), "psi": psi,
                "log_gamma": self._activity(x, pure_loading, psi), "inverse_total_loading_excess": float(excess)}

    def __call__(self, fugacity):
        return self.state(fugacity)["n"]


def fit_model(pure_fits, calibration, excess_loading="factor"):
    """Fit A_12 and C_12 to the two loadings of the binary calibration states at one temperature.

    calibration is (fugacities, loadings), two arrays of shape (states, 2) in bar and mol/kg. The fitted
    variables are A_12 / s and ln(C_12 s), with s the mean total loading of the calibration states.
    """
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f <= 0) or np.any(q < 0) or len(np.unique(f, axis=0)) < 2):
        raise ValueError("Supply component loadings at two or more distinct binary conditions.")
    scale = np.sqrt(np.mean(q * q, axis=0))
    if np.any(scale == 0):
        raise ValueError("Both components need a positive calibration loading.")
    pure_fits = tuple(pure_fits)
    ideal = IASTModel(pure_fits)
    unit = float(q.sum(axis=1).mean())

    def make_model(v):
        return HildebrandRAST(pure_fits, v[0] * unit, math.exp(v[1]) / unit, excess_loading, ideal)

    def residual(v):
        model = make_model(v)
        try:
            predicted = np.array([model(state) for state in f])
            return ((predicted - q) / scale).ravel()
        except (ValueError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
            return np.full(q.size, 1.e5)

    starts = [(0., 0.), (-2., 0.), (1., 0.), (-5., -2.), (1., -2.), (-2., 2.)]
    bounds = [[-20., math.log(1e-3)], [20., math.log(1e3)]]
    return make_model(_best_fit(residual, starts, bounds))


def train(workflow, pure, calibration=None):
    """Fit two dual-site Langmuir isotherms and the pair constants. Return predict(fugacities) ->
    (q1, q2, outside); the flag reports a pure reference fugacity outside the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Hildebrand RAST workflow {workflow!r}.")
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
        outside = any(p > 0 and (p < fit.f_min * (1 - 1e-10) or p > fit.f_max * (1 + 1e-10))
                      for p, fit in zip(state["P0"], fits))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    predict.model = model
    return predict
