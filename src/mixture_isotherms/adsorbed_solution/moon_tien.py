"""Local IAST on a heterogeneous surface with regular or complementary site matching.

Moon and Tien, Chem. Eng. Sci. 43, 2967 (1988), DOI 10.1016/0009-2509(88)80050-2, eqs 1 to 18, 20 to 23.

Each gas i has on a site of adsorption energy e the local Langmuir isotherm q = m_i c P / (1 + c P) (eq 4) with
c = c_0 exp(e / R T) (eq 5). The energies of gas i are uniform on [(e_m)_i, (e_M)_i] (eqs 6 and 12). Then the
pure-component isotherm is the UNILAN equation (eq 8)

    Q = (m / 2 s) ln[(1 + c* exp(s) P) / (1 + c* exp(-s) P)],   s = sqrt(3) sigma / R T (eq 9a)

and in the coordinate L_i = Lambda_i(e_i) of the cumulative distribution (eq 13) the local constant is
c_i(L) = c*_i exp[s_i (2 L - 1)]. On a site that both gases can occupy the local mixture follows IAST with the
local Langmuir isotherms (eqs 14 to 16): sum_i c_i P_i / [exp(pi / m_i) - 1] = 1. The loading of gas i is the
integral of the local loading over its own distribution (eq 11).

Site matching (eq 18) relates the energy coordinates of the two gases on one site:

    regular (RSM):        L_1 = L_2 + S,        |S| <= 1
    complementary (CSM):  L_1 = 1 - L_2 + S',   |S'| <= 1

with 0 <= L_i <= 1 (eq 20). Sites of gas 1 whose partner coordinate falls outside [0, 1] hold gas 1 alone, and
the same for gas 2 (Fig. 11 and the text on p. 2978). |S| = 1 gives two independent pure-component isotherms. RSM with
S = 0 is the matching L_1 = L_2 of Myers (1985), method (2) of Tables 4 to 6 of the paper. The paper chooses
the type and the value of S or S' with binary data: it minimizes the sum of the mean absolute deviation of the
adsorbed mole fraction (eq 22) and the mean relative deviation of the total loading (eq 23).

Here P_i is the partial fugacity in bar and the loading is in mol/kg. The parameters of gas i are those of
unilan.Unilan: capacity m_i, centre 1 / c*_i (bar) and width s_i.

Workflows:
- HIAS_U_matched: UNILAN pure-component fits and RSM with S = 0. It needs the pure-component isotherms only.
- HIAS_U_SM: UNILAN pure-component fits; type and S from binary calibration data (eqs 22 and 23).

With m_1 = m_2 the local IAST is the local extended Langmuir equation, and HIAS_U_matched is HEL_matched_U.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import minimize_scalar

from .unilan import Unilan, fit_unilan

IDS = {"HIAS_U_matched", "HIAS_U_SM"}
KINDS = ("RSM", "CSM")
# Nodes of one Gauss-Legendre panel. A panel spans at most 1 / max(s) in L; the nearest pole of the integrand
# is pi / (2 max(s)) from the real axis in L, so 20 nodes reach the rounding error (as in langmuir/marczewski.py).
NODES, WEIGHTS = np.polynomial.legendre.leggauss(20)
# Step of the grid of S values that the calibration searches before a local refinement.
GRID_STEP = 0.01


def _panels(start, stop, width):
    """Gauss-Legendre nodes and weights in L on [start, stop]."""
    if stop <= start:
        return np.empty(0), np.empty(0)
    count = max(1, math.ceil((stop - start) * width))
    edges = np.linspace(start, stop, count + 1)
    half = .5 * (edges[1:] - edges[:-1])
    points = (.5 * (edges[1:] + edges[:-1])[:, None] + half[:, None] * NODES[None, :]).ravel()
    return points, (half[:, None] * WEIGHTS[None, :]).ravel()


def local_iast(a1, a2, m1, m2):
    """Eqs 14 to 16 for two local Langmuir isotherms with activities a_i = c_i P_i > 0 and capacities m_i.

    Returns the local loadings q_1, q_2 and the reduced spreading pressure pi of eq 15 (arrays).
    """
    a1, a2 = np.asarray(a1, dtype=float), np.asarray(a2, dtype=float)
    # F(pi) = sum a_i / [exp(pi / m_i) - 1] - 1 is convex and decreasing. Newton steps from the largest pure
    # spreading pressure (where F >= 0) stay below the root and converge without a bracket.
    psi = np.maximum(m1 * np.log1p(a1), m2 * np.log1p(a2))
    for _ in range(200):
        e1, e2 = np.expm1(psi / m1), np.expm1(psi / m2)
        value = a1 / e1 + a2 / e2 - 1.
        slope = -(a1 * (e1 + 1.) / (m1 * e1 * e1) + a2 * (e2 + 1.) / (m2 * e2 * e2))
        step = -value / slope
        psi = psi + np.maximum(step, 0.)
        if np.all(step <= 1e-14 * psi):
            break
    e1, e2 = np.expm1(psi / m1), np.expm1(psi / m2)
    x1, x2 = a1 / e1, a2 / e2
    norm = x1 + x2
    x1, x2 = x1 / norm, x2 / norm
    # Pure local loadings at the reference pressures: m (1 - exp(-pi / m)).
    n1, n2 = -m1 * np.expm1(-psi / m1), -m2 * np.expm1(-psi / m2)
    total = 1. / (x1 / n1 + x2 / n2)                                            # eq 14c
    return total * x1, total * x2, psi


@dataclass(frozen=True)
class SiteMatched:
    """Mixture model of eq 11. parameters rows are (m mol/kg, centre bar, s) of the UNILAN fit of each gas.

    kind is "RSM" or "CSM" and shift is S or S' of eq 18. windows holds the fitted fugacity range of each gas.
    """

    parameters: np.ndarray
    kind: str
    shift: float
    windows: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.parameters, dtype=float)
        if p.shape != (2, 3) or not np.isfinite(p).all() or np.any(p[:, :2] <= 0) or np.any(p[:, 2] < 0):
            raise ValueError("Site matching needs m > 0, centre > 0 and s >= 0 for two gases.")
        if self.kind not in KINDS:
            raise ValueError("The type of site matching is RSM or CSM.")
        if not -1. <= self.shift <= 1.:
            raise ValueError("The site-matching constant must satisfy |S| <= 1 (eq 18).")

    def pure(self):
        return [Unilan(*row) for row in np.asarray(self.parameters, dtype=float)]

    def _partner(self, level):
        """Coordinate L_2 of the site of gas 1 at L_1 = level (eq 18)."""
        return level - self.shift if self.kind == "RSM" else 1. - level + self.shift

    def _pure_part(self, gas, f, start, stop):
        """Integral of the local Langmuir loading of one gas alone over L in [start, stop]."""
        m, centre, s = np.asarray(self.parameters, dtype=float)[gas]
        level, weight = _panels(start, stop, max(s, 1.))
        local = math.log(f / centre) + s * (2. * level - 1.)
        return float(m * (weight @ np.exp(local - np.logaddexp(0., local))))

    def state(self, partial_f_bar):
        """Loadings and the largest and smallest local reference fugacity of each gas (NaN if none)."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        p = np.asarray(self.parameters, dtype=float)
        if f[0] == 0 or f[1] == 0:
            q = np.array([float(u.loading(v)) for u, v in zip(self.pure(), f)])
            reference = np.where(f > 0, f, np.nan)
            return q, np.column_stack([reference, reference])
        # The sites that both gases occupy have L_1 in [max(0, S), min(1, 1 + S)] for both types (eq 20).
        low, high = max(0., self.shift), min(1., 1. + self.shift)
        width = max(p[0, 2], p[1, 2], 1.)
        level, weight = _panels(low, high, 2. * width)
        q = np.zeros(2)
        reference = np.full((2, 2), np.nan)
        if len(level):
            partner = self._partner(level)
            log_a1 = math.log(f[0] / p[0, 1]) + p[0, 2] * (2. * level - 1.)
            log_a2 = math.log(f[1] / p[1, 1]) + p[1, 2] * (2. * partner - 1.)
            q1, q2, psi = local_iast(np.exp(log_a1), np.exp(log_a2), p[0, 0], p[1, 0])
            q += np.array([weight @ q1, weight @ q2])
            # Local reference fugacity of gas i: P0_i = [exp(pi / m_i) - 1] / c_i(L).
            for i, log_a in enumerate((log_a1, log_a2)):
                log_f0 = np.log(np.expm1(psi / p[i, 0])) - log_a + math.log(f[i])
                reference[i] = np.exp([log_f0.min(), log_f0.max()])
        # Sites of gas 1 below or above the common range, and the same for gas 2 in its own coordinate.
        for gas, edges in ((0, ((0., low), (high, 1.))), (1, self._single_range_of_gas_2(low, high))):
            for start, stop in edges:
                if stop > start:
                    q[gas] += self._pure_part(gas, f[gas], start, stop)
                    reference[gas] = (np.fmin(reference[gas, 0], f[gas]), np.fmax(reference[gas, 1], f[gas]))
        return q, reference

    def _single_range_of_gas_2(self, low, high):
        ends = sorted((self._partner(low), self._partner(high))) if high > low else (0., 0.)
        return (0., ends[0]), (ends[1], 1.)

    def __call__(self, partial_f_bar):
        q, reference = self.state(partial_f_bar)
        f = np.asarray(partial_f_bar, dtype=float)
        # Convention as for HIAS_binomial: the flag is set if a local reference fugacity of a present gas is
        # outside the fitted range of that gas.
        outside = bool(np.any((f > 0) & ((reference[:, 0] < self.windows[:, 0] * (1 - 1e-10))
                                         | (reference[:, 1] > self.windows[:, 1] * (1 + 1e-10)))))
        return float(q[0]), float(q[1]), outside


def deviation(model, calibration):
    """Eq 22 (mean absolute deviation of x_1) plus eq 23 (mean relative deviation of the total loading)."""
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    predicted = np.array([model.state(row)[0] for row in f])
    measured_total, predicted_total = q.sum(axis=1), predicted.sum(axis=1)
    x_error = np.abs(q[:, 0] / measured_total - predicted[:, 0] / predicted_total).mean()
    return float(x_error + (np.abs(measured_total - predicted_total) / measured_total).mean())


def fit_matching(parameters, windows, calibration):
    """Choose the type and the constant of eq 18 with binary data (eqs 22 and 23).

    Conventions that the paper does not fix: the paper reads the minimum from curves of eqs 22 and 23 against
    S (Fig. 2) and reports S to 0.05. Here both types are evaluated on a grid of S from -1 to 1 with the step
    GRID_STEP, and the best grid point is refined by a bounded scalar search within one step. A tie keeps
    RSM and the smaller |S|.
    """
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape != q.shape or f.shape[1] != 2 or len(f) == 0 or not np.isfinite(f).all()
            or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q < 0)):
        raise ValueError("Calibration needs arrays of shape (states, 2) with positive fugacities and loadings.")
    if np.any(q.sum(axis=1) <= 0):
        raise ValueError("Every calibration state needs a positive total loading.")
    data = (f, q)

    def score(kind, shift):
        return deviation(SiteMatched(parameters, kind, float(shift), windows), data)

    grid = np.linspace(-1., 1., int(round(2. / GRID_STEP)) + 1)
    best = None
    for kind in KINDS:
        for shift in sorted(grid, key=abs):
            value = score(kind, shift)
            if best is None or value < best[0]:
                best = (value, kind, float(shift))
    value, kind, shift = best
    low, high = max(-1., shift - GRID_STEP), min(1., shift + GRID_STEP)
    refined = minimize_scalar(lambda v: score(kind, v), bounds=(low, high), method="bounded",
                              options={"xatol": 1e-6})
    if refined.fun < value:
        value, shift = float(refined.fun), float(refined.x)
    return kind, shift, value


def train(workflow, pure, calibration=None):
    """Fit a UNILAN isotherm to each pure gas at one temperature and return the site-matched mixture model.

    Convention that the paper does not fix: the paper fits m first with a Langmuir equation and then c* and s
    (p. 2970). Here the three UNILAN parameters are fitted together, as in IAST_U and HEL_matched_U.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown Moon and Tien workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_unilan(f, q) for f, q in pure]
    parameters = np.asarray([(u.capacity, u.centre, u.width) for u in fits])
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    windows = np.asarray(windows)
    if workflow == "HIAS_U_matched":
        return SiteMatched(parameters, "RSM", 0., windows)
    kind, shift, _ = fit_matching(parameters, windows, calibration)
    return SiteMatched(parameters, kind, shift, windows)
