"""IAST with the Jensen–Seaton absolute-loading isotherm, DOI 10.1021/la9509460."""
from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.special import expit

from ..core._solution import IASTModel


def _log_loading(henry_branch, compressed_branch, exponent):
    # Smooth minimum of the Henry and compressible high-pressure branches.
    return (np.minimum(henry_branch, compressed_branch)
            - np.log1p(np.exp(-exponent * np.abs(henry_branch - compressed_branch))) / exponent)


@dataclass(frozen=True)
class JensenSeaton:
    """q = K f [1 + {K f / (a (1 + k f))}**c]**(-1/c).

    K is the Henry coefficient (mol/kg/bar), a the capacity (mol/kg),
    k the nonnegative compressibility (1/bar), and c the shape exponent.
    """

    henry: float
    capacity: float
    compressibility: float
    exponent: float

    def __post_init__(self):
        if (not all(math.isfinite(p) and p > 0 for p in
                    (self.henry, self.capacity, self.exponent))
                or not math.isfinite(self.compressibility) or self.compressibility < 0):
            raise ValueError("Jensen–Seaton requires K, a, c > 0 and k >= 0, all finite.")

    def evaluate_log(self, logf):
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        log_k = math.log(self.compressibility) if self.compressibility else -math.inf
        log_h, log_a = math.log(self.henry), math.log(self.capacity)

        def branches(u):
            return log_h + u, log_a + np.logaddexp(0., log_k + u)

        henry_branch, compressed_branch = branches(logf)
        log_q = _log_loading(henry_branch, compressed_branch, self.exponent)
        q = math.exp(log_q)
        transition = self.exponent * (henry_branch - compressed_branch)
        slope = q * (expit(-transition) + expit(transition) * expit(log_k + logf))
        # Normalize by q(f) so the quadrature remains relative even in the
        # Henry limit. The omitted integral is bounded by K*f_low = q(f)*exp(-38).
        lower = log_q - log_h - 38.
        knees = [v for v in (log_a - log_h, -log_k) if lower < v < logf]
        def integrand(u):
            return math.exp(_log_loading(*branches(u), self.exponent) - log_q)
        integral = quad(integrand, lower, logf, points=knees, epsabs=1e-12, epsrel=2e-11)[0]
        return float(q), float(slope), float(q * integral)

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        log_k = math.log(self.compressibility) if self.compressibility else -math.inf
        with np.errstate(divide="ignore"):
            logf = np.log(f)
        q = np.exp(_log_loading(math.log(self.henry) + logf,
                                math.log(self.capacity) + np.logaddexp(0., log_k + logf),
                                self.exponent))
        return float(q) if q.ndim == 0 else q

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


def fit_jensen_seaton(fugacity, loading):
    """Fit one pure-component isotherm to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all()
            or not np.isfinite(q).all() or np.any(f < 0) or np.any(q < 0)
            or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    f_scale, q_scale = f.max(), q.max()
    logf = np.log(f) - math.log(f_scale)
    target = q / q_scale
    positive = target > 0
    log_h = np.max(np.log(target[positive]) - logf[positive])

    def residual(v):
        k = np.expm1(v[2])
        log_k = math.log(k) if k > 0 else -math.inf
        compressed = v[1] + np.logaddexp(0., log_k + logf)
        return np.exp(_log_loading(v[0] + logf, compressed, math.exp(v[3]))) - target

    # The compressibility coordinate is log(1+k*f_max), allowing k=0.
    bounds = ([log_h - 12, -18., 0., math.log(.025)],
              [log_h + 24, 18., 25., math.log(64.)])
    best = None
    for k_start in (.01, 1., 10.):
        for c_start in (.5, 1., 2.):
            start = [log_h, -math.log1p(k_start), math.log1p(k_start), math.log(c_start)]
            result = least_squares(residual, start, bounds=bounds, x_scale="jac",
                                   ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=600)
            if result.success and np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                best = result
            if best is not None and best.cost < 1e-25:
                break
        if best is not None and best.cost < 1e-25:
            break
    if best is None:
        raise ValueError("Jensen–Seaton pure-component fit did not converge.")
    h, a, k, c = best.x
    return JensenSeaton(math.exp(h + math.log(q_scale) - math.log(f_scale)),
                        math.exp(a) * q_scale, math.expm1(k) / f_scale, math.exp(c))


def train(pure):
    """Train IAST–JS and flag extrapolation using its two pure reference fugacities."""
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_jensen_seaton(f, q) for f, q in pure]
    model = IASTModel(fits)
    bounds = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        bounds.append((f[f > 0].min(), f.max()))

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(v > 0 and (v < lo*(1-1e-10) or v > hi*(1+1e-10))
                      for v, (lo, hi) in zip(state["P0"], bounds))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
