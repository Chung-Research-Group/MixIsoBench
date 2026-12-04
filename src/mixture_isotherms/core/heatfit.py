"""Heat of adsorption from pure-component isotherms at two temperatures or more, with the method of AIM HeatFit.

AIM is the adsorption software of Hassan et al., Comput. Phys. Commun. 319 (2026) 109944,
https://github.com/Chung-Research-Group/AIM. This module has the two methods of its HeatFit
part. The code is new. The numerical results agree with the results that AIM published.

Clausius-Clapeyron method
    The heat dH does not change with loading or temperature. Then the isotherm at T is the
    isotherm at a reference temperature T_ref with a scaled fugacity:

        q(T, f) = q_ref(theta f),    theta(T) = exp(-dH / R (1 / T - 1 / T_ref))

    The steps are those of AIM: (1) fit the isotherm at T_ref, (2) find theta at each other
    temperature by least squares on the loading, (3) find dH by least squares on theta,
    (4) fit the isotherm again to the data of all temperatures at the scaled fugacities.

    The method does not use the form of the isotherm. A mixture model whose pure-component isotherms
    scale in this way gives, at T, the loadings of the model at T_ref at the scaled component
    fugacities. This is exact for the ideal adsorbed solution theory and for the explicit
    Langmuir forms. For the other workflows it is the same assumption: no other temperature
    term. The scaling keeps the symmetry of the Jacobian matrix dn_i/dln f_j.

Virial method
    ln f = ln q + (1 / T) sum_i a_i q^i + sum_j b_j q^j, with the same coefficients at all
    temperatures. The isosteric heat changes with loading: dH(q) = R sum_i a_i q^i.

dH is negative for an exothermic adsorption. The unit is kJ/mol.
"""

from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

R = 8.314462618                 # J/(mol K)
T_TOL_K = 1e-5
_GRID = 0.05                    # spacing of the reference isotherm table in ln f
_LIMIT_KJ = 150.0               # |dH| above this value is not a physical adsorption heat
_ERRORS = (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError)


def theta(delta_h, t_ref, temperature):
    """Factor on the fugacity at ``temperature`` for a heat ``delta_h`` in kJ/mol."""
    temperature = np.asarray(temperature, dtype=float)
    return np.exp(-np.asarray(delta_h, dtype=float) * 1000.0 / R * (1.0 / temperature - 1.0 / float(t_ref)))


def _prepare(curve):
    """One gas as a sorted list of (T, f, q) with positive fugacities."""
    gas = []
    for temperature in sorted(curve):
        f, q = (np.asarray(v, dtype=float) for v in curve[temperature])
        if f.ndim != 1 or f.shape != q.shape or not (np.isfinite(f).all() and np.isfinite(q).all()):
            raise ValueError("pure-component data must be paired, finite, one-dimensional arrays")
        keep = f > 0
        if len(np.unique(f[keep])) < 2 or not np.any(q[keep] > 0):
            raise ValueError(f"insufficient positive-pressure pure-component data at {temperature} K")
        order = np.argsort(f[keep], kind="stable")
        gas.append((float(temperature), f[keep][order], q[keep][order]))
    return gas


def reference_temperature(curves, t_ref=None):
    """The reference temperature: the given one, or the lowest temperature that all gases have (the default of AIM)."""
    shared = [t for t in sorted(curves[0]) if all(any(abs(t - u) <= T_TOL_K for u in curve) for curve in curves[1:])]
    if t_ref is None:
        if not shared:
            raise ValueError("The heat fit needs one temperature at which each gas has a pure-component isotherm")
        return float(shared[0])
    for t in shared:
        if abs(t - float(t_ref)) <= T_TOL_K:
            return float(t)
    raise ValueError(f"Each gas needs a pure-component isotherm at the reference temperature {t_ref} K")


class _Table:
    """A pure-component isotherm q(ln f) from a model that takes one state. Values come from the model when they are first needed."""

    def __init__(self, value):
        self._value, self._nodes = value, {}

    def _node(self, k):
        if k not in self._nodes:
            try:
                q = float(self._value(math.exp(k * _GRID)))
            except _ERRORS:
                q = math.nan
            self._nodes[k] = q
        return self._nodes[k]

    def __call__(self, log_f):
        x = np.asarray(log_f, dtype=float) / _GRID
        low = np.floor(x).astype(int)
        part = x - low
        nodes = {k: self._node(k) for k in np.unique(np.r_[low, low + 1])}
        return (1.0 - part) * np.array([nodes[k] for k in low]) + part * np.array([nodes[k + 1] for k in low])


def shift(table, f, q, limit):
    """ln theta that brings the loadings q at fugacities f onto the reference isotherm: least squares on the loading."""
    log_f = np.log(f)

    def sse(s):
        if abs(s) > limit:
            return 1e12 * (1.0 + abs(s) - limit)
        value = float(np.sum((q - table(log_f + s)) ** 2))
        return value if math.isfinite(value) else 1e12
    start = sse(0.0)
    step = min(0.5, 0.25 * limit)
    trial = [(sse(s), s) for s in (-step, step)]
    lowest = min(trial)
    if lowest[0] >= start:                              # the minimum is between the two trial values
        res = minimize_scalar(sse, bracket=(-step, 0.0, step), method="brent", options={"xtol": 1e-10})
    else:
        res = minimize_scalar(sse, bracket=(0.0, lowest[1]), method="brent", options={"xtol": 1e-10})
    if not (res.success and math.isfinite(res.fun) and res.fun < 1e11):
        raise RuntimeError("the fit of the fugacity factor did not converge")
    return float(res.x)


def heat(temperatures, factors, t_ref, *, log=False):
    """dH in kJ/mol and the RMSE in theta: least squares of theta against the Clausius-Clapeyron form (step 3 of AIM).

    AIM uses the deviations of theta. Then a temperature far from T_ref, where theta is small, has little
    weight. With ``log`` the fit uses the deviations of ln theta, and each temperature has the same weight.
    """
    t = np.asarray(temperatures, dtype=float)
    factors = np.asarray(factors, dtype=float)
    away = np.abs(t - t_ref) > T_TOL_K
    if not away.any():
        raise ValueError("The heat fit needs pure-component isotherms at two temperatures or more for each gas")
    x = 1.0 / t - 1.0 / t_ref
    slope = float(np.sum(x[away] * np.log(factors[away])) / np.sum(x[away] ** 2))     # line through (0, 0)
    value = float(np.clip(-slope * R / 1000.0, -_LIMIT_KJ, _LIMIT_KJ))
    if not log:
        res = least_squares(lambda h: factors - theta(h[0], t_ref, t), [value], bounds=([-_LIMIT_KJ], [_LIMIT_KJ]),
                            xtol=1e-14, ftol=1e-14, gtol=1e-14)
        value = float(res.x[0])
    return value, float(np.sqrt(np.mean((factors - theta(value, t_ref, t)) ** 2)))


@dataclass(frozen=True)
class HeatModel:
    """A workflow at a reference temperature, with one heat for each gas. Call ``at(T)`` for the model at one temperature."""

    workflow: str
    t_ref: float
    delta_h: tuple                 # kJ/mol for each gas
    factors: tuple                 # for each gas: ((T, theta from step 2), ...)
    rmse: tuple                    # for each gas: RMSE of step 3 in theta
    refitted: bool                 # False: the model is the fit at t_ref only (step 4 was not possible)
    reference: object              # the mixture model at t_ref: f -> (q1, q2, outside)

    def scale(self, temperature):
        """The factor on the fugacity of each gas at one temperature."""
        return theta(self.delta_h, self.t_ref, temperature)

    def at(self, temperature):
        temperature = float(temperature)
        if not (math.isfinite(temperature) and temperature > 0):
            raise ValueError("the temperature must be positive")
        factor, reference = self.scale(temperature), self.reference

        def model(partial_f_bar):
            return reference(np.asarray(partial_f_bar, dtype=float) * factor)
        return model


def train(workflow, curves, fit, *, t_ref=None, calibration=None, log=False):
    """Fit a workflow at a reference temperature and the heat of each gas.

    ``curves`` has, for each gas, a mapping from temperature (K) to (fugacity in bar, absolute
    loading in mol/kg). ``fit(pure, binary)`` fits the workflow to one pure-component isotherm for each
    gas and returns the mixture model f -> (q1, q2, outside). With ``log`` the heat comes from
    ln theta and not from theta (see ``heat``).

    ``calibration`` maps a temperature to (component fugacities, loadings) of binary states.
    The last fit uses the states of all temperatures at the scaled fugacities. The first fit
    only gives the pure-component isotherms at T_ref, which a binary calibration does not change. It
    therefore uses the states of the temperature nearest to T_ref as they are.
    """
    if len(curves) != 2:
        raise ValueError("two pure-component isotherm sets are required")
    gases = [_prepare(curve) for curve in curves]
    if any(len(gas) < 2 for gas in gases):
        raise ValueError("The heat fit needs pure-component isotherms at two temperatures or more for each gas")
    t_ref = reference_temperature(curves, t_ref)
    calibration = calibration or {}

    def binary(scale=None):
        if not calibration:
            return None
        if scale is None:
            return calibration[min(calibration, key=lambda t: abs(t - t_ref))]
        f = np.vstack([np.asarray(states[0], dtype=float) * scale(t) for t, states in calibration.items()])
        return f, np.vstack([np.asarray(states[1], dtype=float) for states in calibration.values()])

    at_ref = [next((f, q) for t, f, q in gas if abs(t - t_ref) <= T_TOL_K) for gas in gases]
    first = fit(tuple(at_ref), binary())
    delta_h, factors, rmse = [], [], []
    for c, gas in enumerate(gases):
        def value(f, c=c):
            return first(np.array([f, 0.0]) if c == 0 else np.array([0.0, f]))[c]
        table, found = _Table(value), []
        for t, f, q in gas:
            if abs(t - t_ref) <= T_TOL_K:
                found.append((t, 1.0))
                continue
            limit = _LIMIT_KJ * 1000.0 / R * abs(1.0 / t - 1.0 / t_ref)
            found.append((t, math.exp(shift(table, f, q, limit))))
        h, error = heat([t for t, _ in found], [v for _, v in found], t_ref, log=log)
        delta_h.append(h)
        factors.append(tuple(found))
        rmse.append(error)

    pooled = []
    for gas, found in zip(gases, factors):
        f = np.concatenate([f * v for (_, f, _), (_, v) in zip(gas, found)])
        q = np.concatenate([q for _, _, q in gas])
        order = np.argsort(f, kind="stable")
        pooled.append((f[order], q[order]))
    try:
        reference, refitted = fit(tuple(pooled), binary(lambda t: theta(delta_h, t_ref, t))), True
    except _ERRORS:
        reference, refitted = first, False              # for example a tabulated isotherm: one loading at each fugacity
    return HeatModel(workflow, t_ref, tuple(delta_h), tuple(factors), tuple(rmse), refitted, reference)


def virial(curve, n_a, n_b):
    """Virial fit of one gas at all its temperatures by linear least squares on ln f.

    Returns a dict: ``a`` (K, with powers of the loading), ``b``, ``rmse`` in ln f with
    N - n_a - n_b in the denominator, and ``heat_zero`` = R a_0 in kJ/mol.
    """
    if n_a < 1 or n_b < 1:
        raise ValueError("the virial equation needs one a and one b coefficient or more")
    gas = _prepare(curve)
    if len(gas) < 2:
        raise ValueError("The virial fit needs pure-component isotherms at two temperatures or more")
    rows, target = [], []
    for t, f, q in gas:
        keep = q > 0
        f, q = f[keep], q[keep]
        rows.append(np.column_stack([q ** i / t for i in range(n_a)] + [q ** j for j in range(n_b)]))
        target.append(np.log(f) - np.log(q))
    matrix, target = np.vstack(rows), np.concatenate(target)
    if len(target) <= n_a + n_b:
        raise ValueError("The virial fit has more coefficients than points")
    scale = np.abs(matrix).max(axis=0)
    coefficients = np.linalg.lstsq(matrix / scale, target, rcond=None)[0] / scale
    residual = matrix @ coefficients - target
    return {"a": coefficients[:n_a], "b": coefficients[n_a:],
            "rmse": float(np.sqrt(np.sum(residual ** 2) / (len(target) - n_a - n_b))),
            "heat_zero": float(R * coefficients[0] / 1000.0)}


def virial_heat(a, loading):
    """dH in kJ/mol at each loading from the a coefficients of the virial fit."""
    return R * np.polyval(np.asarray(a, dtype=float)[::-1], np.asarray(loading, dtype=float)) / 1000.0
