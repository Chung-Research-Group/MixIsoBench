"""Langmuir mixture on a surface with a two-dimensional Gaussian distribution of the adsorption energies.

Jaroniec and Rudzinski, Surf. Sci. 52, 641 (1975), DOI 10.1016/0039-6028(75)90093-X.

A patch has the energy e_1 for gas 1 and e_2 for gas 2. The local isotherm is the Langmuir equation for the
mixture with b_i = exp(e_i / kT) / K_i (eqs 6 and 7), and the energies have the joint Gaussian distribution of
eqs 12 to 14, with the standard deviations gamma_i, the mean energies ebar_i and the correlation coefficient rho
(eq 15). The total coverage is eq 9 (eq 11 written out):

    theta_t(p_1, p_2) = double integral of (b_1 p_1 + b_2 p_2) / (1 + b_1 p_1 + b_2 p_2) chi_12(e_1, e_2) de_1 de_2
    chi_12 = exp{-[(e*_1)**2 - 2 rho e*_1 e*_2 + (e*_2)**2] / [2 (1 - rho**2)]} / [2 pi gamma_1 gamma_2
             (1 - rho**2)**(1/2)],   e*_i = (e_i - ebar_i) / gamma_i                                 (14)

The paper prints only the total coverage. The coverage of each gas is the same integral of its own term of the
local Langmuir equation, b_i p_i / (1 + b_1 p_1 + b_2 p_2); the sum of the two is eq 9. The pure-component isotherm of gas
i is eq 9 with one gas: the Langmuir isotherm averaged over a Gaussian distribution of ln b_i with the mean
ln bbar_i = ebar_i / kT - ln K_i and the standard deviation s_i = gamma_i / kT. Only bbar_i and s_i enter the
equations; K_i and ebar_i do not separate. At low coverage the loadings are C_1 p_1 and C_2 p_2 with
C_i = bbar_i exp(s_i**2 / 2) for any rho (eqs 21 to 23 for rho = 0).

rho is not given by the pure-component isotherms. The paper fits rho = 0.95 to binary data (ethane and ethylene on Nuxit-AL)
and takes rho = 0 in a second example (carbon monoxide and nitrogen on cesium iodide), where it also fits the
monolayer capacity to binary data. rho = 1 pairs the energies by rank (the matched-energy model of Marczewski et
al., HEL_matched_U, with Gaussian distributions); rho = 0 makes them independent.

Conventions of this module that the paper does not fix:

* The amount adsorbed is N_m theta_i with one monolayer capacity N_m for the two gases (the paper writes
  N = N_m theta). The pure-component fit is one joint least-squares fit of N_m, bbar_1, s_1, bbar_2 and s_2 to the absolute
  loadings of both pure-component isotherms at one temperature. The paper takes gamma_i and ebar_i from the method of Ross
  and Olivier.
* rho is fitted between -1 and 1 to the two loadings of the binary calibration states, each loading divided by
  the root-mean-square calibration loading of its gas. If a fitted width s_i is zero, rho has no effect; the fit
  then returns the value of smallest |rho| on its grid, zero.
* The integrals are trapezoid sums over the standard normal variables on [-8, 8] with the step 0.05; s_i is at
  most 20, where the error of this sum is below 1e-8.
* Fugacity in bar replaces pressure; b is in 1/bar and the loadings are in mol/kg.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

IDS = {"JR_Gaussian_rho"}
NODES = np.linspace(-8., 8., 321)
WEIGHTS = np.full(NODES.shape, NODES[1] - NODES[0]) * np.exp(-.5 * NODES ** 2) / math.sqrt(2. * math.pi)
WEIGHTS[[0, -1]] *= .5
LARGEST_WIDTH = 20.
LARGEST_CAPACITY = 100.


def _occupancy(log_terms):
    """Langmuir terms b_i p_i / (1 + sum_j b_j p_j) from ln(b_i p_i) on the last axis."""
    total = np.logaddexp(0., np.logaddexp.reduce(log_terms, axis=-1))
    return np.exp(log_terms - total[..., None])


def gaussian_langmuir(fugacity, log_affinity, width):
    """theta of one gas: the Langmuir isotherm averaged over ln b = ln bbar + s u, u standard normal."""
    f = np.atleast_1d(np.asarray(fugacity, dtype=float))
    theta = np.zeros(f.shape)
    positive = f > 0
    log_bp = np.log(f[positive])[:, None] + log_affinity + width * NODES[None, :]
    theta[positive] = np.exp(log_bp - np.logaddexp(0., log_bp)) @ WEIGHTS
    return theta


def mixture_coverage(fugacity, log_affinity, width, correlation):
    """theta_1 and theta_2 of the two gases from eq 9 with the distribution of eq 14."""
    f = np.asarray(fugacity, dtype=float)
    a, s = np.asarray(log_affinity, dtype=float), np.asarray(width, dtype=float)
    rho = float(correlation)
    with np.errstate(divide="ignore"):
        log_f = np.log(f)
    if abs(rho) == 1.:
        u1 = NODES
        log_terms = np.stack((log_f[0] + a[0] + s[0] * u1, log_f[1] + a[1] + s[1] * rho * u1), axis=-1)
        return WEIGHTS @ _occupancy(log_terms)
    u1, v = NODES[:, None], NODES[None, :]
    u2 = rho * u1 + math.sqrt(1. - rho * rho) * v
    log_terms = np.stack((np.broadcast_to(log_f[0] + a[0] + s[0] * u1, u2.shape), log_f[1] + a[1] + s[1] * u2),
                         axis=-1)
    return np.einsum("i,j,ijk->k", WEIGHTS, WEIGHTS, _occupancy(log_terms))


@dataclass(frozen=True)
class GaussianLangmuirMixture:
    """capacity N_m (mol/kg), log_affinity ln bbar_i (b in 1/bar), width s_i = gamma_i / kT, correlation rho."""

    capacity: float
    log_affinity: tuple
    width: tuple
    correlation: float
    windows: np.ndarray

    def __post_init__(self):
        a, s = np.asarray(self.log_affinity, dtype=float), np.asarray(self.width, dtype=float)
        if (not math.isfinite(self.capacity) or self.capacity <= 0 or a.shape != (2,) or s.shape != (2,)
                or not np.isfinite(a).all() or not np.isfinite(s).all() or np.any(s < 0) or np.any(s > LARGEST_WIDTH)
                or not -1. <= self.correlation <= 1.):
            raise ValueError("The model needs N_m > 0, finite ln bbar_i, 0 <= s_i <= 20 and -1 <= rho <= 1.")

    def pure(self, component, fugacity):
        """Loading (mol/kg) of one gas alone."""
        return self.capacity * gaussian_langmuir(fugacity, self.log_affinity[component], self.width[component])

    def henry(self):
        """C_i of eq 23 times N_m: bbar_i exp(s_i**2 / 2) N_m."""
        return self.capacity * np.exp(np.asarray(self.log_affinity) + .5 * np.asarray(self.width) ** 2)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            loading = self.capacity * mixture_coverage(f, self.log_affinity, self.width, self.correlation)
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = self.pure(i, f[i])[0]
        outside = np.any(present & ((f < self.windows[:, 0] * (1 - 1e-10)) | (f > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def _checked(fugacity, loading):
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    return f, q


def fit_pure(pure):
    """Joint fit of N_m, ln bbar_i and s_i to the absolute loadings of the two pure-component isotherms."""
    data = [_checked(f, q) for f, q in pure]
    q_scale = max(q.max() for _, q in data)
    f_scale = [f.max() for f, _ in data]

    def residual(v):
        capacity = math.exp(v[0])
        return np.concatenate([capacity * gaussian_langmuir(f / scale, v[1 + 2 * i], v[2 + 2 * i]) - q / q_scale
                               for i, ((f, q), scale) in enumerate(zip(data, f_scale))])

    lower = [math.log(1.0001), -60., 0., -60., 0.]
    upper = [math.log(LARGEST_CAPACITY), 60., LARGEST_WIDTH, 60., LARGEST_WIDTH]
    best = None
    for capacity in (1.2, 3.):
        for width in (.5, 2.5, 6.):
            start = [math.log(capacity)]
            for f, q in data:
                # The Henry coefficient of the model is N_m bbar exp(s**2 / 2).
                henry = (q / q_scale / (f / f.max())).max()
                start += [math.log(henry / capacity) - .5 * width ** 2, width]
            start = np.clip(start, lower, upper)
            result = least_squares(residual, start, bounds=(lower, upper), x_scale="jac",
                                   ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=2000)
            if np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
    if best is None:
        raise ValueError("The Gaussian Langmuir isotherm did not fit the pure-component isotherms.")
    v = best.x
    if v[0] > math.log(LARGEST_CAPACITY) - 1e-3:
        raise ValueError("The pure-component isotherms are too close to lines: they do not identify the capacity N_m.")
    return (math.exp(v[0]) * q_scale, (v[1] - math.log(f_scale[0]), v[3] - math.log(f_scale[1])),
            (float(v[2]), float(v[4])))


def fit_correlation(capacity, log_affinity, width, windows, calibration):
    """Fit rho to the two loadings of the binary calibration states."""
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q < 0)):
        raise ValueError("Calibration requires positive fugacities of both gases and nonnegative loadings.")
    scale = np.sqrt(np.mean(q * q, axis=0))
    if np.any(scale <= 0):
        raise ValueError("Calibration requires a positive loading of each gas.")

    def cost(rho):
        predicted = np.array([capacity * mixture_coverage(state, log_affinity, width, rho) for state in f])
        return float((((predicted - q) / scale) ** 2).sum())

    trials = np.linspace(-1., 1., 21)
    values = np.array([cost(rho) for rho in trials])
    # If the cost does not depend on rho (a gas with s_i = 0), take the value of smallest |rho| among the ties.
    ties = np.flatnonzero(values <= values.min() * (1. + 1e-9) + 1e-15)
    i = int(ties[np.argmin(np.abs(trials[ties]))])
    refined = minimize_scalar(cost, bounds=(trials[max(i - 1, 0)], trials[min(i + 1, len(trials) - 1)]),
                              method="bounded", options={"xatol": 1e-10})
    rho = float(refined.x) if refined.fun < values[i] * (1. - 1e-9) - 1e-15 else float(trials[i])
    return GaussianLangmuirMixture(capacity, log_affinity, width, rho, windows)


def train(workflow, pure, calibration=None):
    """Fit the two pure-component isotherms jointly and rho to the binary calibration states (f, q), arrays (states, 2)."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Gaussian Langmuir workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    capacity, log_affinity, width = fit_pure(pure)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    model = fit_correlation(capacity, log_affinity, width, np.asarray(windows), calibration)

    def predict(fugacities):
        return model(fugacities)

    predict.model = model
    return predict
