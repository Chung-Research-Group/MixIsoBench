"""Bilayer adsorption of a binary gas mixture on a homogeneous surface with an unlike stacking constant.

Garbacz, Dabrowski and Jaroniec, Thin Solid Films 94, 79 (1982), DOI 10.1016/0040-6090(82)90033-5,
eqs 24, 28 (layer i = 2), 33 to 36, 37 and 38.

M sites of one size for both gases (the paper treats molecules of one size). v = M - N_A(1) - N_B(1) is the
number of bare sites. The equilibrium conditions of the paper give, for the bilayer (no third layer):

    eq 24:  N_k(1) - N_A/k(2) - N_B/k(2) = K_k p_k v               (bare first-layer molecules of gas k)
    eq 28:  N_k/l(2) = K_k/l p_k [N_l(1) - N_A/l(2) - N_B/l(2)]    (gas k in layer 2 on top of gas l)

and with M = v + N_A(1) + N_B(1) (eqs 33 and 34):

    (N(1) - N(2)) / v = K_A p_A + K_B p_B
    N(2) / v = C_A p_A**2 + C_B p_B**2 + C_AB p_A p_B
    eq 35: C_k = K_k K_k/k      (= K_k / p_s,k with the BET assumption of eq 23)
    eq 36: C_AB = K_A K_B/A + K_B K_A/B

The paper prints only the total coverage (eq 37). The loading of each gas here is the count of its molecules in
the two layers, from eqs 24 and 28:

    theta_A = (K_A p_A + 2 C_A p_A**2 + C_AB p_A p_B) / Xi
    theta_B = (K_B p_B + 2 C_B p_B**2 + C_AB p_A p_B) / Xi
    Xi = 1 + K_A p_A + K_B p_B + C_A p_A**2 + C_B p_B**2 + C_AB p_A p_B

Only the sum C_AB of the two unlike constants enters the loadings. Each loading is p_k d(ln Xi)/d(p_k), so
d(q1)/d(ln f2) = d(q2)/d(ln f1) for every C_AB. The sum of the two loadings is eq 37; with p_B = 0 the loading
of A is the pure-component isotherm of eq 38, theta = K p (1 + 2 L p) / (1 + K p (1 + L p)) with L = 1 / p_s.

With C_AB = K_A L_B + K_B L_A (molecule k on molecule l has the constant of k on k) the total is eq 40, and the
model is the workflow Jaroniec_associates (Jaroniec 1978, eq 29). The paper prints that assumption (eq 39) as
K_k = K_k/l; that literal form does not give eq 40 and does not give the pure-component isotherm for two equal gases.

Conventions of this module (the paper has no fit rule):
* The pure-component fit is that of Jaroniec_associates: one monolayer capacity M for both gases and free constants K_k
  and L_k = K_k/k. L_k is a fitted constant, not the vapour pressure of eq 23.
* The unlike constant C_AB comes from binary data. It is fitted to the two loadings of the calibration states,
  each divided by its root-mean-square calibration loading. The result also reports
  omega = C_AB / (K_A L_B + K_B L_A); omega = 1 is the closure of eq 40.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

from ..core._cohort_fit import data_key
from .jaroniec_associates import fit_pair

IDS = frozenset({"Garbacz_bilayer"})
# Range of ln(C_AB f_A,max f_B,max), the unlike term at the largest pure-component fugacities, in the calibration fit.
LOG_CROSS_RANGE = (-30., 25.)


@dataclass(frozen=True)
class GarbaczBilayer:
    """capacity is M (mol/kg); first is (K_A, K_B), second is (L_A, L_B) = (K_A/A, K_B/B) and cross is C_AB,
    all per bar (C_AB per bar squared). windows holds the fugacity range of each pure-component isotherm."""

    capacity: float
    first: np.ndarray
    second: np.ndarray
    cross: float
    windows: np.ndarray

    def __post_init__(self):
        k, l = np.asarray(self.first, dtype=float), np.asarray(self.second, dtype=float)
        if (k.shape != (2,) or l.shape != (2,) or not np.isfinite(k).all() or not np.isfinite(l).all()
                or not math.isfinite(self.capacity) or self.capacity <= 0 or np.any(k <= 0) or np.any(l < 0)
                or not math.isfinite(self.cross) or self.cross < 0):
            raise ValueError("The bilayer model needs M > 0, K > 0, L >= 0 and C_AB >= 0 for two gases.")

    @property
    def omega(self):
        """C_AB divided by the closure value K_A L_B + K_B L_A of eq 40 (nan if the closure value is zero)."""
        closure = self.first[0] * self.second[1] + self.first[1] * self.second[0]
        return self.cross / closure if closure > 0 else math.nan

    def layers(self, partial_f_bar):
        """Fractions of the M sites: bare sites v, bare first-layer molecules of each gas (eq 24), and second-layer
        molecules N(2) (eq 34), all divided by M."""
        f = self._check(partial_f_bar)
        bare = self.first * f
        upper = (self.first * self.second) @ (f * f) + self.cross * f[0] * f[1]
        vacant = 1. / (1. + bare.sum() + upper)
        return {"vacant": vacant, "bare": bare * vacant, "second": upper * vacant}

    def coverage(self, partial_f_bar):
        """Molecules of each gas for each site (eqs 24 and 28)."""
        f = self._check(partial_f_bar)
        bare = self.first * f
        same = self.first * self.second * f * f
        mixed = self.cross * f[0] * f[1]
        xi = 1. + bare.sum() + same.sum() + mixed
        return (bare + 2. * same + mixed) / xi

    def __call__(self, partial_f_bar):
        f = self._check(partial_f_bar)
        loading = self.capacity * self.coverage(f)
        if not np.isfinite(loading).all():
            raise ValueError("The bilayer model loading exceeds its finite numerical range.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)

    @staticmethod
    def _check(partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        return f


def fit_cross(base, calibration):
    """Fit C_AB of eq 36 to binary calibration loadings, with the pure-component constants of base kept fixed."""
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all() or np.any(f <= 0) or np.any(q < 0)):
        raise ValueError("Calibration requires positive fugacities and both component loadings.")
    scale = np.sqrt(np.mean(q * q, axis=0))
    if np.any(scale == 0):
        raise ValueError("Both components need a positive calibration loading.")
    unit = 1. / (base.windows[0, 1] * base.windows[1, 1])

    def model(log_x):
        return GarbaczBilayer(base.capacity, base.first, base.second, unit * math.exp(log_x), base.windows)

    def residual(v):
        trial = model(v[0])
        return ((np.array([trial(state)[:2] for state in f]) - q) / scale).ravel()

    closure = base.first[0] * base.second[1] + base.first[1] * base.second[0]
    starts = [math.log(closure / unit)] if closure > 0 else []
    starts += [-20., -5., -1., 1., 5., 15.]
    best = None
    for start in starts:
        start = min(max(start, LOG_CROSS_RANGE[0]), LOG_CROSS_RANGE[1])
        trial = least_squares(residual, [start], bounds=([LOG_CROSS_RANGE[0]], [LOG_CROSS_RANGE[1]]),
                              x_scale=1., ftol=1e-14, xtol=1e-14, gtol=1e-14, max_nfev=400)
        if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
    if best is None:
        raise ValueError("The unlike stacking constant could not be fitted to the calibration loadings.")
    return model(float(best.x[0]))


def train(workflow, pure, calibration=None):
    """Fit both pure gases with one monolayer capacity (eq 38), then C_AB to the binary calibration states.
    Return predict(fugacities) -> (q1, q2, outside); the flag reports a partial fugacity outside its pure-component range."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Garbacz workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    key = data_key(pure)
    capacity, first, second = fit_pair(key)
    windows = np.asarray([(f[0], f[-1]) for f, q in key])
    base = GarbaczBilayer(capacity, first, second, 0., windows)
    return fit_cross(base, calibration)
