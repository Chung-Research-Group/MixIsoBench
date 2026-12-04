"""Binary adsorption with Dubinin-Astakhov pure-component isotherms: MPD, MPDA and independent co-adsorption.

Source: D. Wintgens, "Description de l'adsorption mixte, par les charbons nanoporeux, de vapeurs correspondant
à des liquides miscibles et immiscibles", doctoral thesis, Université de Neuchâtel (December 1999; imprimatur
1 February 2000). Equation numbers are those of the thesis. The thesis reprints F. Stoeckli, D. Wintgens,
A. Lavanchy and M. Stöckli, Adsorpt. Sci. Technol. 15, 677 (1997), DOI 10.1177/026361749701500904, and
D. Wintgens, A. Lavanchy and F. Stoeckli, Adsorpt. Sci. Technol. 17, 761 (1999).

Pure-component isotherm, eqs 3, 11 and 12 (Dubinin-Astakhov, DA; n = 2 is Dubinin-Radushkevich, DR, eq 4):

    q = q0 exp[-(A / E)^n],   A = R T ln(f_s / f),   q0 = W0 / V_m,   E = beta E0.

Myers-Prausnitz-Dubinin (MPD, eqs 35, 38, 40 to 44) and its DA form (MPDA, eq 46) are the ideal adsorbed
solution theory with these pure-component isotherms. The integral of eq 40 is, with s = E / (R T) and
y = ln(f_s / f) / s,

    psi(f) = q0 (s / n) Gamma(1/n, y^n)          (eq 46; for n = 2 this is eq 44, with erf)

where Gamma(a, u) is the upper incomplete gamma function (eq 47). Workflows IAST_DR (MPD, n = 2) and IAST_DA
(MPDA, free n) solve psi_1 = psi_2 with p_i = x_i p_i^0 (eq 35) and the total of eq 38 with IASTModel.

Independent co-adsorption, eqs 50 and 51: each vapour fills the micropore volume that the other leaves free,
W_1 = (W0 - W_2) theta_1(f_1) and W_2 = (W0 - W_1) theta_2(f_2), with theta_i = q_i^pure / q0_i. The two
linear equations give the explicit solution (my algebra)

    W_1 / W0 = theta_1 (1 - theta_2) / (1 - theta_1 theta_2),   and the same with 1 and 2 exchanged.

Workflow ICA_DA uses DA pure-component fits for both gases. With Langmuir fillings this solution is the extended
Langmuir equation with a free capacity for each gas.

Conventions of this module (the thesis does not fix them for a pure-data fit):

- The saturation fugacity f_s of each gas is a fitted constant of its pure-component isotherm. For a gas above its
  critical temperature it is a pseudo-saturation fugacity with no physical meaning. The thesis uses the
  measured saturation pressures, the liquid molar volumes and the affinity coefficients; the fit replaces
  them by q0, f_s and s = E / (R T), so the temperature is not needed.
- Above f_s the micropores are full: q = q0 and psi grows as q0 ln(f / f_s). This keeps the isotherm
  monotone at every fugacity. The DA expression itself is not used above f_s.
- The exponent is bounded to 1 <= n <= 7, the range that the thesis states after eq 12. For n >= 1 the
  isotherm is continuous, monotone and has a finite slope. The DA isotherm has no Henry law: at low fugacity
  the loading falls faster than any power of f, but psi(f) is finite and goes to zero.
- In ICA_DA the volume fraction of gas i is q_i / q0_i. This assumes that both pure-component limits fill the same
  micropore volume W0, as eqs 50 and 51 do; then the liquid molar volumes cancel.
- Fit: absolute loading residuals at one temperature, scaled by the largest loading, with a fixed set of
  starts from the linear form of eq 13.

The thesis does not say that the independent co-adsorption model is thermodynamically consistent. It is
not in general. MPD and MPDA are IAST and are consistent.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import gamma, gammaincc

from ..core._cohort_fit import data_key
from ..core._solution import IASTModel

IAST_WORKFLOWS = {"IAST_DR": 2.0, "IAST_DA": None}
ICA_WORKFLOWS = {"ICA_DA": None}
IDS = frozenset(IAST_WORKFLOWS) | frozenset(ICA_WORKFLOWS)
EXPONENT_BOUNDS = (1.0, 7.0)
# Bounds of the fit for ln(q0 / q_max), ln(s) and ln(f_s / f_max).
LOG_CAPACITY_BOUNDS = (-1.0, 15.0)
LOG_SCALE_BOUNDS = (-8.0, 8.0)
LOG_SATURATION_MAX = 40.0


@dataclass(frozen=True)
class DubininAstakhov:
    """q = q0 exp{-[ln(f_s / f) / s]^n} for f < f_s and q = q0 for f >= f_s.

    capacity q0 (mol/kg), saturation f_s (bar), scale s = E / (R T) (dimensionless) and exponent n.
    """

    capacity: float
    saturation: float
    scale: float
    exponent: float

    def __post_init__(self):
        values = (self.capacity, self.saturation, self.scale, self.exponent)
        if not all(math.isfinite(v) and v > 0 for v in values):
            raise ValueError("The DA isotherm needs q0 > 0, f_s > 0, s > 0 and n > 0, all finite.")

    def log_filling(self, logf):
        """ln(theta) with theta = q / q0, and d(theta)/d(ln f)."""
        y = (math.log(self.saturation) - logf) / self.scale
        if y <= 0:
            return 0., 0.
        power = y ** self.exponent
        return -power, math.exp(-power) * self.exponent * power / (y * self.scale)

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of the loading over ln f from zero fugacity (eq 46)."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        q0, s, n = self.capacity, self.scale, self.exponent
        full = q0 * s / n * gamma(1. / n)
        y = (math.log(self.saturation) - logf) / s
        if y <= 0:
            return q0, 0., full - q0 * s * y
        log_theta, slope = self.log_filling(logf)
        return q0 * math.exp(log_theta), q0 * slope, full * float(gammaincc(1. / n, y ** n))

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        with np.errstate(divide="ignore"):
            y = np.maximum(np.log(self.saturation / f), 0.) / self.scale
        q = self.capacity * np.exp(-y ** self.exponent)
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_dubinin(fugacity, loading, exponent=None):
    """Fit q0, f_s, s (and n if exponent is None) to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    if exponent is not None and not EXPONENT_BOUNDS[0] <= exponent <= EXPONENT_BOUNDS[1]:
        raise ValueError(f"The DA exponent must lie in {EXPONENT_BOUNDS}.")
    f_scale, q_scale = f.max(), q.max()
    u, target = np.log(f / f_scale), q / q_scale
    lower_saturation = float(u.min())

    def unpack(v):
        return (v[0], v[1], v[2], exponent) if exponent is not None else tuple(v)

    def residual(v):
        log_q, log_s, saturation, n = unpack(v)
        y = np.maximum(saturation - u, 0.) / math.exp(log_s)
        return np.exp(log_q - y ** n) - target

    lower = [LOG_CAPACITY_BOUNDS[0], LOG_SCALE_BOUNDS[0], lower_saturation]
    upper = [LOG_CAPACITY_BOUNDS[1], LOG_SCALE_BOUNDS[1], LOG_SATURATION_MAX]
    if exponent is None:
        lower.append(EXPONENT_BOUNDS[0])
        upper.append(EXPONENT_BOUNDS[1])
    positive = target > 0
    best = None
    for n_start in ((exponent,) if exponent is not None else (1.2, 2.0, 4.0)):
        for saturation in (0.1, 1.0, 4.0, 12.0, 30.0):
            # Linear form of eq 13 at fixed f_s and n: ln q = ln q0 - (ln(f_s / f))^n / s^n.
            design = np.column_stack((np.ones(positive.sum()), -(saturation - u[positive]) ** n_start))
            (log_q, inverse), *_ = np.linalg.lstsq(design, np.log(target[positive]), rcond=None)
            if not np.isfinite(inverse) or inverse <= 0:
                continue
            start = [float(np.clip(log_q, lower[0] + 1e-6, upper[0] - 1e-6)),
                     float(np.clip(-math.log(inverse) / n_start, lower[1] + 1e-6, upper[1] - 1e-6)),
                     saturation]
            if exponent is None:
                start.append(n_start)
            result = least_squares(residual, start, bounds=(lower, upper), x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=600)
            if np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The DA pure-component fit did not converge.")
    log_q, log_s, saturation, n = unpack(best.x)
    return DubininAstakhov(float(math.exp(log_q) * q_scale), float(math.exp(saturation) * f_scale),
                           float(math.exp(log_s)), float(n))


def independent_coadsorption(log_theta_1, log_theta_2):
    """Volume fractions of eqs 50 and 51 from the two pure fillings, given as ln(theta)."""
    if log_theta_1 > 0 or log_theta_2 > 0:
        raise ValueError("A filling cannot exceed one.")
    if log_theta_1 == 0 and log_theta_2 == 0:
        raise ValueError("Both gases fill the whole micropore volume; independent co-adsorption is undefined.")
    shared = -math.expm1(log_theta_1 + log_theta_2)
    free_1, free_2 = -math.expm1(log_theta_1), -math.expm1(log_theta_2)
    return math.exp(log_theta_1) * free_2 / shared, math.exp(log_theta_2) * free_1 / shared


def _windows(key):
    return [(f[0], f[-1]) for f, _ in key]


def train(workflow, pure, calibration=None):
    """Fit both pure gases independently at one temperature and return predict(fugacities)."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Dubinin mixture workflow {workflow!r}.")
    key = data_key(pure)
    exponent = IAST_WORKFLOWS.get(workflow, ICA_WORKFLOWS.get(workflow))
    fits = [fit_dubinin(np.asarray(f), np.asarray(q), exponent) for f, q in key]
    windows = _windows(key)

    if workflow in IAST_WORKFLOWS:
        model = IASTModel(fits)

        def predict(fugacities):
            state = model.state(fugacities)
            outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10))
                          for v, (lo, hi) in zip(state["P0"], windows))
            return float(state["n"][0]), float(state["n"][1]), bool(outside)

        predict.pure = tuple(fits)
        return predict

    def predict(fugacities):
        f = np.asarray(fugacities, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        logs = [fit.log_filling(math.log(v))[0] if v > 0 else -math.inf for fit, v in zip(fits, f)]
        fractions = independent_coadsorption(*logs)
        outside = any(v > 0 and (v < lo * (1 - 1e-10) or v > hi * (1 + 1e-10)) for v, (lo, hi) in zip(f, windows))
        return fits[0].capacity * fractions[0], fits[1].capacity * fractions[1], bool(outside)

    predict.pure = tuple(fits)
    return predict
