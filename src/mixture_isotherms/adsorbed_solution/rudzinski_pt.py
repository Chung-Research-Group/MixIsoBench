"""Potential theory approach to binary adsorption with Dubinin-Astakhov pure-component isotherms and fitted limit pressures.

Rudzinski, Nieszporek, Moon and Rhee, Chem. Eng. Sci. 50, 2641 (1995), DOI 10.1016/0009-2509(95)00100-J.

Pure-component isotherm, eq 110 (the Dubinin-Astakhov equation, eq 88, with the factor 1/n of eq 94 put into M):

    ln N = ln M - (kT / E)**r [ln(p' / p)]**r

The paper fits M, kT/E, r and the limit pressure p' to each pure-component isotherm (Table 3). p' is a fitted number and
not the saturation pressure.

Mixture, eq 111 (the potential theory condition with p' in place of the saturation pressure p_s of eq 100),
the Raoult law of eq 20 (p_i = p0_i X_i) and the rules of the ideal adsorbed solution for the amounts, eqs 21
to 23:

    ln(X_1 p'_1 / p_1) = (E_1 / E_2) ln(X_2 p'_2 / p_2)              (111)
    X_1 + X_2 = 1                                                   (21)
    1 / N_t = X_1 / N_1(p0_1) + X_2 / N_2(p0_2),  p0_i = p_i / X_i  (22)
    N_i = X_i N_t                                                   (23)

Eq 111 is eq 125 with beta_12 = E_1 / E_2 and c_12 = ln p'_1 - beta_12 ln p'_2 (Table 4 of the paper). With
x = (kT / E_1) ln(p'_1 / p0_1) = (kT / E_2) ln(p'_2 / p0_2), the common reduced adsorption potential, eqs 111
and 21 give one equation in x:

    (p_1 / p'_1) exp[x E_1 / kT] + (p_2 / p'_2) exp[x E_2 / kT] = 1,

and N_i(p0_i) = M_i exp(-x**r_i). The paper derives eq 111 from equal spreading pressures (eqs 47, 96 to 99 and
120 to 124). The derivation holds if the pure-component curves coalesce: with r_1 = r_2 and M_1 E_1 = M_2 E_2 the model
gives the loadings of the ideal adsorbed solution. For other fitted constants it is a different mixture rule and
the loadings are in general not reciprocal (d N_1 / d ln p_2 differs from d N_2 / d ln p_1).

Conventions of this module that the paper does not fix:

* The pure-component fit minimizes absolute loading residuals, the rule of the package. The paper minimizes the squared
  difference of ln N (eq 112).
* p' is kept at or above the largest fugacity of the pure-component data. For p >= p' (x <= 0) the pure-component loading is M,
  the limit of eq 110. This value enters eq 22 when p0_i > p'_i.
* Fugacity in bar replaces pressure; the loadings are in mol/kg.

The paper also gives eq 100 (p' equal to the saturation pressure) and eq 125 with beta_12 and c_12 found by a
coalescence of the two pure-component curves. Eq 100 needs saturation pressures; eq 125 has no objective function in the
paper. Neither is a workflow here; `coalescence_constants` gives beta_12 and c_12 of eq 111 for comparison with
Table 4.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq, least_squares

IDS = {"PT_DA"}
# Bounds of the pure-component fit. The exponent r of the Dubinin-Astakhov equation, and kT/E.
SMALLEST_EXPONENT, LARGEST_EXPONENT = 0.3, 8.
SMALLEST_SLOPE, LARGEST_SLOPE = 1e-3, 20.
# Largest ln(p' / largest pure-component fugacity) and largest M / largest pure-component loading of a fit.
LARGEST_LOG_LIMIT = 40.
LARGEST_CAPACITY = 1e3


@dataclass(frozen=True)
class DubininAstakhov:
    """Eq 110: N = M exp{-[(kT/E) ln(p'/f)]**r} for f < p', and N = M for f >= p'.

    capacity is M (mol/kg), limit is p' (bar), slope is kT/E and exponent is r.
    """

    capacity: float
    limit: float
    slope: float
    exponent: float

    def __post_init__(self):
        values = (self.capacity, self.limit, self.slope, self.exponent)
        if not all(math.isfinite(v) and v > 0 for v in values):
            raise ValueError("The Dubinin-Astakhov isotherm needs finite M > 0, p' > 0, kT/E > 0 and r > 0.")

    def filling(self, potential):
        """N / M at the reduced potential x = (kT/E) ln(p'/f); one for x <= 0."""
        x = np.maximum(np.asarray(potential, dtype=float), 0.)
        return np.exp(-x ** self.exponent)

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        with np.errstate(divide="ignore"):
            x = self.slope * (math.log(self.limit) - np.log(f))
        q = self.capacity * self.filling(x)
        q = np.where(f > 0, q, 0.)
        return float(q) if q.ndim == 0 else q


def fit_dubinin_astakhov(fugacity, loading):
    """Fit M, p', kT/E and r of eq 110 to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    f_scale, q_scale = f.max(), q.max()
    log_x, target = np.log(f / f_scale), q / q_scale

    def residual(v):
        log_m, log_limit, log_slope, r = v
        x = math.exp(log_slope) * (log_limit - log_x)            # log_limit >= 0, so x >= 0 at each datum
        return math.exp(log_m) * np.exp(-x ** r) - target

    lower = np.array([math.log(.5), 0., math.log(SMALLEST_SLOPE), SMALLEST_EXPONENT])
    upper = np.array([math.log(LARGEST_CAPACITY), LARGEST_LOG_LIMIT, math.log(LARGEST_SLOPE), LARGEST_EXPONENT])
    # Starts: the linear regression of eq 112 (ln N against [ln(p'/p)]**r) on a grid of r and p'.
    starts = []
    for r in (.5, 1., 1.5, 2., 3., 4.5, 6.5):
        for log_limit in (.02, .3, 1., 2.5, 5., 10., 20.):
            t = (log_limit - log_x) ** r
            design = np.column_stack((np.ones_like(t), -t))
            (log_m, power), *_ = np.linalg.lstsq(design, np.log(target), rcond=None)
            if power <= 0:
                continue
            start = np.clip([log_m, log_limit, math.log(power) / r, r], lower, upper)
            starts.append((float(np.sum(residual(start) ** 2)), start))
    starts.sort(key=lambda item: item[0])
    best = None
    for _, start in starts[:8]:
        result = least_squares(residual, start, bounds=(lower, upper), x_scale="jac",
                               ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=2000)
        if np.isfinite(result.cost) and (best is None or result.cost < best.cost):
            best = result
    if best is None:
        raise ValueError("The Dubinin-Astakhov equation did not fit the pure-component isotherm.")
    log_m, log_limit, log_slope, r = best.x
    return DubininAstakhov(math.exp(log_m) * q_scale, math.exp(log_limit) * f_scale, math.exp(log_slope), float(r))


def coalescence_constants(gas_1, gas_2):
    """beta_12 = E_1 / E_2 and c_12 = ln p'_1 - beta_12 ln p'_2 of eqs 111 and 125, in the pressure unit of p'."""
    beta = gas_2.slope / gas_1.slope
    return beta, math.log(gas_1.limit) - beta * math.log(gas_2.limit)


@dataclass(frozen=True)
class PotentialTheory:
    """Binary mixture of eqs 111 and 21 to 23 for two Dubinin-Astakhov gases."""

    gases: tuple
    windows: np.ndarray

    def state(self, partial_f_bar):
        """Common reduced potential x, adsorbed fractions X_i, pure reference fugacities p0_i and loadings."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        present = f > 0
        if not present.any():
            return {"x": math.inf, "X": np.zeros(2), "P0": np.zeros(2), "n": np.zeros(2)}
        slope = np.array([g.slope for g in self.gases])
        limit = np.array([g.limit for g in self.gases])
        with np.errstate(divide="ignore"):
            log_term = np.log(f) - np.log(limit)                    # ln(p_i / p'_i)
        # Each present gas alone gives X_i = 1 at x_i = (kT/E_i) ln(p'_i / p_i); the root is below the smallest.
        alone = np.where(present, -slope * log_term, math.inf)
        high = alone.min()

        def balance(x):
            return np.logaddexp.reduce(np.where(present, log_term + x / np.where(present, slope, 1.), -math.inf))

        low = high - (slope[present].max() * math.log(2.) + 1.)
        while balance(low) > 0.:
            low -= 2. * (high - low)
        x = high if present.sum() == 1 else brentq(balance, low, high, xtol=1e-14, rtol=1e-15, maxiter=500)
        fraction = np.where(present, np.exp(np.where(present, log_term + x / slope, -math.inf)), 0.)
        fraction /= fraction.sum()
        filling = np.array([g.filling(x) for g in self.gases])
        reference = np.array([g.capacity for g in self.gases]) * filling        # N_i(p0_i), eq 22
        total = 1. / np.sum(np.where(present, fraction / reference, 0.))
        with np.errstate(divide="ignore", invalid="ignore"):
            p0 = np.where(present, f / fraction, 0.)
        return {"x": float(x), "X": fraction, "P0": p0, "n": total * fraction}

    def __call__(self, partial_f_bar):
        state = self.state(partial_f_bar)
        p0 = state["P0"]
        outside = bool(np.any((p0 > 0) & ((p0 < self.windows[:, 0] * (1 - 1e-10))
                                          | (p0 > self.windows[:, 1] * (1 + 1e-10)))))
        return float(state["n"][0]), float(state["n"][1]), outside


def train(workflow, pure, calibration=None):
    """Fit eq 110 to each pure gas at one temperature and return the mixture of eqs 111 and 21 to 23.

    The flag reports a pure reference fugacity p0_i = p_i / X_i outside the range of the pure-component data of gas i.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown potential theory workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    gases = tuple(fit_dubinin_astakhov(f, q) for f, q in pure)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return PotentialTheory(gases, np.asarray(windows))
