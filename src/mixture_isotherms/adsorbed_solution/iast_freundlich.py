"""IAST with the Freundlich pure-component isotherm, solved in the spreading pressure.

Source: Gamba, Rota, Storti, Carra and Morbidelli, AIChE J. 35, 959 (1989), DOI 10.1002/aic.690350609.
The code uses eqs 1 to 5 with an ideal adsorbed phase (activity coefficients equal to one) and the Freundlich
isotherm of eq 14. This is the case "classic IAST, Freundlich" of Tables 7 and 8 of the paper. The paper reports
that this case gives a large error for H2S and CO2 on H-mordenite, because the Freundlich isotherm has no Henry
limit. The modified IAST and RAST of the same paper need parameters from binary data. They are not in this module.

Pure-component isotherm (eq 14), with f the fugacity in bar and q the loading in mol/kg:

    q = A f**(1 / beta)

Spreading pressure of a pure gas (eq 2), psi = pi A / (R T) in mol/kg:

    psi = integral of q d ln f from zero fugacity = beta q = beta A f**(1 / beta)

At the spreading pressure of the mixture the pure reference fugacity of gas i is f_i0 = (psi / (beta_i A_i))**beta_i.
Eq 1 gives the adsorbed mole fraction x_i = f_i / f_i0 and eq 3 gives one equation for psi:

    sum_i f_i (beta_i A_i / psi)**beta_i = 1

The left side decreases with psi, so the root is unique. Total loading (eqs 4 and 5 with constant activity
coefficients) and component loadings:

    1 / q_t = sum_i x_i / q_i(f_i0) = sum_i x_i beta_i / psi,    q_i = x_i q_t

For equal beta the solution is explicit: q_i = A_i**beta f_i (sum_j A_j**beta f_j)**(1 / beta - 1).
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq, least_squares

IDS = {"IAST_F"}
# The fit keeps the exponent 1 / beta in this interval. The upper end is a linear isotherm (beta = 1).
EXPONENT_RANGE = (0.01, 1.)


@dataclass(frozen=True)
class Freundlich:
    """q = A f**(1 / beta) (eq 14). A is in mol/kg/bar**(1 / beta) and beta has no unit."""

    coefficient: float
    beta: float

    def __post_init__(self):
        if (not all(math.isfinite(p) for p in (self.coefficient, self.beta))
                or self.coefficient <= 0 or self.beta <= 0):
            raise ValueError("The Freundlich isotherm requires A > 0 and beta > 0, both finite.")

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        loading = self.coefficient * math.exp(logf / self.beta)
        return loading, loading / self.beta, self.beta * loading

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        q = self.coefficient * f ** (1. / self.beta)
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        return self.beta * self.loading(fugacity)


def fit_freundlich(fugacity, loading):
    """Fit one pure-component isotherm to absolute loading residuals at one temperature.

    The paper does not give a fit rule. It tabulates A and beta of each gas (Table 8). The fit keeps the
    exponent 1 / beta in EXPONENT_RANGE, so that the fitted isotherm is concave or linear (beta >= 1).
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
        log_a, exponent = v
        return np.exp(log_a + exponent * u) - target

    starts = [(0., exponent) for exponent in (0.1, 0.3, 0.6, 1.)]
    positive = target > 0
    if np.count_nonzero(positive) >= 2 and np.ptp(u[positive]) > 0:
        # Start from the line through the points in logarithmic coordinates.
        slope, intercept = np.polyfit(u[positive], np.log(target[positive]), 1)
        starts.append((float(np.clip(intercept, -19., 19.)), float(np.clip(slope, *EXPONENT_RANGE))))
    bounds = ([-20., EXPONENT_RANGE[0]], [20., EXPONENT_RANGE[1]])
    best = None
    for start in starts:
        result = least_squares(residual, start, bounds=bounds, x_scale="jac",
                               ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=800)
        if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
            best = result
    if best is None:
        raise ValueError("The Freundlich pure-component fit did not converge.")
    log_a, exponent = best.x
    exponent = float(min(max(exponent, EXPONENT_RANGE[0]), EXPONENT_RANGE[1]))
    return Freundlich(float(math.exp(log_a) * q_scale / f_scale ** exponent), 1. / exponent)


def iast_state(pure, fugacity):
    """Solve eqs 1 to 5 for two Freundlich gases at the partial fugacities (bar).

    The result has the loadings n (mol/kg), the adsorbed mole fractions x, the pure reference fugacities P0
    (bar, NaN for an absent gas) and the reduced spreading pressure psi (mol/kg).
    """
    if len(pure) != 2:
        raise ValueError("Two Freundlich isotherms are required.")
    f = np.asarray(fugacity, dtype=float)
    if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Provide two finite, nonnegative fugacities in bar.")
    loading, x, reference = np.zeros(2), np.zeros(2), np.full(2, np.nan)
    present = f > 0
    if not present.any():
        return {"n": loading, "x": x, "P0": reference, "psi": 0.}
    if not present.all():
        i = int(np.argmax(present))
        loading[i], x[i], reference[i] = pure[i].loading(f[i]), 1., f[i]
        return {"n": loading, "x": x, "P0": reference, "psi": pure[i].beta * loading[i]}
    beta = np.array([gas.beta for gas in pure])
    offset = np.log(beta * np.array([gas.coefficient for gas in pure]))          # ln(beta_i A_i)
    logf = np.log(f)

    def terms(s):
        """ln of f_i (beta_i A_i / psi)**beta_i at s = ln psi. This is ln x_i at the root (eq 1)."""
        return logf + beta * (offset - s)

    def closure(s):
        return float(np.logaddexp(*terms(s)))                                    # eq 3: ln(sum_i x_i) = 0

    # ln psi of each pure gas at its partial fugacity. At the largest one a term is one, so the sum is above one.
    alone = offset + logf / beta
    low = float(alone.max())
    # Each term is at most one half here, so the sum is at most one.
    high = float((alone + math.log(2.) / beta).max())
    if closure(low) <= 0.:
        s = low
    elif closure(high) >= 0.:
        s = high
    else:
        s = brentq(closure, low, high, xtol=1e-15, rtol=1e-15, maxiter=200)
    for _ in range(3):
        # Newton steps on the convex, decreasing closure: d(closure)/ds = -sum_i beta_i x_i.
        t = terms(s)
        weight = np.exp(t - np.logaddexp(*t))
        s += closure(s) / float(weight @ beta)
    t = terms(s)
    x = np.exp(t - np.logaddexp(*t))
    psi = math.exp(s)
    total = psi / float(x @ beta)                                                # eqs 4 and 5
    with np.errstate(over="ignore"):
        reference = np.exp(beta * (s - offset))                                  # f_i0 = f_i / x_i
    return {"n": total * x, "x": x, "P0": reference, "psi": psi}


def train(workflow, pure, calibration=None):
    """Fit both gases and return the IAST prediction. The flag reports a pure reference fugacity outside
    the fitted range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Freundlich IAST workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    isotherms = [fit_freundlich(f, q) for f, q in pure]
    bounds = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        bounds.append((f[f > 0].min(), f.max()))

    def predict(fugacities):
        state = iast_state(isotherms, fugacities)
        outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                      for v, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
