"""Binary adsorbed-solution and generalized Langmuir workflows.

Each train call applies at a single temperature. Equations and DOIs are given
in the model modules and the workflow registry. Calibration fits component
loadings, with each component scaled by its RMS calibration loading.
"""
from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares

from ..thermodynamic_langmuir import _generalized_langmuir as gl
from ..core._solution import DampedWilsonRAST, IASTModel, PureIsotherm
from ..thermodynamic_langmuir._thermodynamic_langmuir import PredictiveANRTL, ThermodynamicLangmuir
from ..core.models import fit_pure

RAST = {"RAST_DSL": ("dsl", "DSL"), "RAST_T": ("toth", "T"),
        "RAST_T_generalized": ("toth_wide", "T")}
CHEN = {"Chen_gL", "Chen_gL_predictive"}
IDS = set(RAST) | CHEN | {"aNRTL_tL_predictive", "IAST_tL"}


def _best_fit(residual, starts, bounds, *, steps=180):
    lower, upper = np.asarray(bounds, dtype=float)
    solutions = []
    for seed in starts:
        initial = np.clip(seed, lower + 1e-9, upper - 1e-9)
        try:
            opt = least_squares(residual, initial, bounds=(lower, upper),
                                ftol=1e-9, xtol=1e-9, gtol=1e-9, max_nfev=steps)
        except (ValueError, RuntimeError, FloatingPointError, OverflowError, np.linalg.LinAlgError):
            continue
        # Keep a start that stops at the evaluation limit too: it may have the lowest cost.
        if np.isfinite(opt.cost) and np.max(abs(opt.fun)) < 1e4:
            solutions.append(opt)
        if solutions and solutions[-1].cost < 1e-23:
            break
    if not solutions:
        raise ValueError("Calibration or pure-component isotherm regression failed at all starting points.")
    return min(solutions, key=lambda result: result.cost).x


@lru_cache(maxsize=64)
def _pure_activity(pressures, loadings, area, fixed_capacity=None):
    f, q = np.asarray(pressures), np.asarray(loadings)
    if len(np.unique(f[f > 0])) < 3 or not (q.max() > 0):
        raise ValueError("At least three positive fugacities and a positive loading are required.")
    scale = np.sqrt(np.mean(q*q))
    affinity = 1 / np.median(f[f > 0])
    capacity = area * q.max()

    def unpack(v):
        common = fixed_capacity if fixed_capacity is not None else np.exp(v[0])
        return common, np.exp(v[-2]), v[-1]

    def residual(v):
        cap, k, tau = unpack(v)
        pred = gl.pure_uptake(f, cap, k, tau, area)
        return (pred - q) / scale

    log_k = np.log(affinity)
    starts = [[log_k, tau] for tau in (0., -2., 2., -4., 4.)]
    bounds = [[log_k - 25, -8.], [log_k + 25, 8.]]
    if fixed_capacity is None:
        starts = [[np.log(capacity * factor), *s] for s in starts for factor in (1.1, 3.)]
        bounds = [[np.log(capacity * 0.99), *bounds[0]], [np.log(capacity * 1e3), *bounds[1]]]
    return unpack(_best_fit(residual, starts, bounds))


def _calibrate(factory, calibration, *, wilson):
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or q.shape != f.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or (f <= 0).any() or (q < 0).any()):
        raise ValueError("Calibration requires positive fugacities and both component loadings.")
    if wilson and len(np.unique(f, axis=0)) < 2:
        raise ValueError("Three Wilson parameters require at least two distinct binary data points.")
    scale = np.sqrt(np.mean(q*q, axis=0))
    if (scale == 0).any():
        raise ValueError("Both gases must have a positive calibration loading.")

    def residual(v):
        try:
            model = factory(v)
            pred = np.array([model.q(p) if isinstance(model, gl.ChenGL) else model(p) for p in f])
            return ((pred - q) / scale).ravel()
        except (ValueError, RuntimeError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
            return np.full(q.size, 1e5)

    if wilson:
        c = 1 / q.sum(axis=1).mean()
        starts = np.log([[1, 1, c], [.4, .6, c], [2, 2, c], [.3, 3, c], [3, .3, c]])
        bounds = np.log([[.01, .01, .001], [100, 100, 1000]])
    else:
        starts = [[tau] for tau in (0., -4., 4., -7., 7.)]
        bounds = [[-8.], [8.]]
    return factory(_best_fit(residual, starts, bounds))


def train(workflow, pure, calibration=None, *, area_ratios=None):
    """Fit a workflow and return a function of two component fugacities (bar).

    For generalized Langmuir, supply molecular area ratios A1/Av and A2/Av.
    Component 1 sets the common surface area. Supplying ratios of one assumes
    equal molecular areas. No molecular areas are inferred from gas labels.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown activity workflow {workflow}")
    data = tuple((tuple(f), tuple(q)) for f, q in pure)
    if len(data) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    positive_ranges = []
    for f, q in data:
        fa, qa = np.asarray(f), np.asarray(q)
        if (fa.ndim != 1 or qa.shape != fa.shape or not np.isfinite(fa).all()
                or not np.isfinite(qa).all() or (fa < 0).any() or (qa < 0).any()
                or not (fa > 0).any()):
            raise ValueError("Invalid pure-component fugacity or loading.")
        positive_ranges.append((fa[fa > 0].min(), fa.max()))
    if workflow in RAST:
        method, family = RAST[workflow]
        fit = [PureIsotherm(family, fit_pure(method, f, q).parameters) for f, q in data]
        model = _calibrate(lambda v: DampedWilsonRAST(fit, np.exp(v)), calibration, wilson=True)
    elif workflow in CHEN:
        areas = np.asarray(area_ratios, dtype=float)
        if areas.shape != (2,) or not np.isfinite(areas).all() or (areas <= 0).any():
            raise ValueError("Chen generalized Langmuir requires two positive molecular area ratios.")
        cap, k1, t1 = _pure_activity(*data[0], areas[0])
        _, k2, t2 = _pure_activity(*data[1], areas[1], cap)

        def make_chen(v):
            return gl.ChenGL(cap, [k1, k2], [t1, t2], float(v[0]), areas)

        model = make_chen([0]) if workflow == "Chen_gL_predictive" else _calibrate(
            make_chen, calibration, wilson=False)
    else:
        fits = [ThermodynamicLangmuir(*_pure_activity(*d, 1.)) for d in data]
        model = IASTModel(fits) if workflow == "IAST_tL" else PredictiveANRTL(fits)

    def predict(partial_f):
        f = np.asarray(partial_f, dtype=float)
        if isinstance(model, gl.ChenGL):
            q, required = model.q(f), f
        elif isinstance(model, PredictiveANRTL):
            state = model.diagnostics(f)
            q, required = state["n"], state["P0"]
        else:
            state = model.state(f)
            q, required = state["n"], state["P0"]
        outside = any(v > 0 and (v < lo*(1-1e-10) or v > hi*(1+1e-10))
                      for v, (lo, hi) in zip(required, positive_ranges))
        return float(q[0]), float(q[1]), bool(outside)

    return predict
