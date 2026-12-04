"""Cook–Basmadjian binary monolayer correlation, using Danner's linear-volume construction.

Fugacities in bar (ideal gas), loadings in mol/kg, proportional to cc(STP)/g for both
species. Danner (1966), section 5.4.6, Eqs. 5.31–5.36. Pure-component isotherms are monotone
piecewise-linear tables. No continuation beyond the last measured loading or pressure.
"""
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq

IDS = {"Cook_Basmadjian"}


def _mean_log_pressure(q, p, limit):
    """Integrate log(p(q)) exactly between linear interpolation knots, including q=0."""
    knots = np.r_[0., q[(q > 0) & (q < limit)], limit]
    pressures = np.interp(knots, q, p)
    low, high = pressures[:-1], pressures[1:]
    average = np.log(high) - 1.
    # Integral of log(p) over a linear segment. log1p avoids cancellation at small slopes.
    r = (high[1:] - low[1:]) / low[1:]
    average[1:] += np.log1p(r) / r
    return np.dot(np.diff(knots), average) / limit


def train(workflow, pure, calibration=None):
    if workflow not in IDS or len(pure) != 2:
        raise ValueError("Cook–Basmadjian requires two pure monolayer isotherms.")
    curves = []
    for pressure, loading in pure:
        p, q = np.asarray(pressure, float), np.asarray(loading, float)
        if (p.ndim != 1 or q.shape != p.shape or len(p) < 2 or
                not (np.isfinite(p).all() and np.isfinite(q).all()) or min(p) < 0 or min(q) < 0):
            raise ValueError("Supply paired finite, nonnegative pure pressure and loading data.")
        idx = np.argsort(p)
        p, q = p[idx], q[idx]
        if p[0] != 0:
            p, q = np.r_[0., p], np.r_[0., q]
        if q[0] != 0 or np.any(np.diff(p) <= 0) or np.any(np.diff(q) <= 0):
            raise ValueError("Inverting the pure-component isotherm requires strictly increasing pressure and loading from the origin.")
        curves.append((p, q))

    @lru_cache(maxsize=128)
    def endpoints(total):
        limits = [float(np.interp(total, p, q)) for p, q in curves]
        if max(limits) > min(q[-1] for p, q in curves):
            return None
        logs = [_mean_log_pressure(curves[0][1], curves[0][0], v) -
                _mean_log_pressure(curves[1][1], curves[1][0], v) for v in limits]
        return limits, logs

    def model(partial_f_bar):
        f = np.asarray(partial_f_bar, float)
        if f.shape != (2,) or not np.isfinite(f).all() or min(f) < 0:
            raise ValueError("Two finite nonnegative partial pressures are required.")
        total = float(f.sum())
        if total == 0:
            return 0., 0., False
        if min(f) == 0:
            i = int(np.argmax(f))
            p,q = curves[i]
            if total > p[-1]:
                return np.nan, np.nan, True
            result = [0., 0.]
            result[i] = float(np.interp(total, p, q))
            return result[0], result[1], bool(total < p[1])
        if any(total > p[-1] for p,q in curves):
            return np.nan, np.nan, True
        limits_logs = endpoints(total)
        if limits_logs is None:
            return np.nan, np.nan, True
        (v1, v2), (a1, a2) = limits_logs
        y1, y2 = f / total
        if max(abs(a1), abs(a2)) < 1e-12 and np.isclose(v1, v2, rtol=1e-12, atol=0):
            return y1*v1, y2*v1, any(total < p[1] for p,q in curves)
        if a1*a2 <= 0:
            raise ValueError("Opposite or vanishing limiting log separation factors: the monotone monolayer construction is ambiguous.")
        def closure(z):
            return np.logaddexp(np.log(y1) - z*a2, np.log(y2) + (1-z)*a1)
        z = brentq(closure, 0., 1.)
        loading = v1 + z*(v2-v1)
        x1 = np.exp(np.log(y1)-z*a2)
        x2 = np.exp(np.log(y2)+(1-z)*a1)
        return loading*x1, loading*x2, any(total < p[1] for p,q in curves)
    return model
