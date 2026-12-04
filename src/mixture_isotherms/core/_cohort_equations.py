"""Binary occupancy models. Inputs are component fugacities in bar and loadings in mol/kg."""

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .models import FittedPure, _iast


def bet(f, q, b, ell):
    """Explicit first-layer and higher-layer model for one site type."""
    upper = ell * f
    first = (b - ell) * f
    if upper.sum() >= 1 or 1 + first.sum() <= 0:
        raise ValueError("BET mixture is outside its finite domain (the multilayer loading diverges)")
    return q * (upper / (1 - upper.sum()) + first / (1 + first.sum()))


def sized_langmuir(f, q, b, order):
    """Two binary filling orders of the size-corrected extended Langmuir model."""
    i = int(np.argmin(q))
    if order == "P2":
        i = 1 - i
    j = 1 - i
    with np.errstate(divide="ignore"):
        log_u = np.log(b) + np.log(f)
    power = q[j] / q[i] * np.logaddexp(0., log_u[j])
    denominator = np.logaddexp(power, log_u[i])
    result = np.empty(2)
    result[i] = q[i] * np.exp(log_u[i] - denominator)
    result[j] = q[j] * expit(log_u[j]) * np.exp(power - denominator)
    return result


def levan(f, q, b):
    """Two-term LeVan–Vermeulen approximation, retaining the log correction."""
    if not np.any(f):
        return np.zeros(2)
    with np.errstate(divide="ignore"):
        log_u = np.log(b) + np.log(f)
    log_sum = np.logaddexp(*log_u)
    x = np.exp(log_u - log_sum)
    spread = np.logaddexp(0., log_sum)
    correction = expit(log_sum) - spread
    if log_sum < np.log(1e-4):
        u = np.exp(log_sum)
        correction = u * u * (-.5 + u * (2/3 - .75*u))
    return x * (q*spread + np.dot(q, x)*correction)


def multisite_pure(f, M, a, b):
    """Solve vacancy + a*b*f*vacancy**a = 1; adsorption = occupied sites * M/a."""
    out = np.zeros_like(f, dtype=float)
    positive = f > 0
    log_c = np.log(a*b) + np.log(f[positive])
    t = np.logaddexp(0., log_c)/a
    for _ in range(24):
        log_occupied = log_c - a*t
        balance = np.logaddexp(-t, log_occupied)
        derivative = -(np.exp(-t - balance) + a*np.exp(log_occupied - balance))
        step = balance / derivative
        t -= step
        if np.all(abs(step) <= 2e-14*(1+abs(t))):
            break
    out[positive] = M * np.exp(log_c - a*t) / a
    return out


def multisite(f, M, a, b):
    if not np.any(f):
        return np.zeros(2)
    with np.errstate(divide="ignore"):
        log_count = np.log(a*b) + np.log(f)
    def closure(t):
        return np.logaddexp(-t, np.logaddexp.reduce(log_count - a*t))
    upper = float(np.logaddexp(0., np.logaddexp.reduce(log_count)) / min(1., min(a)))
    # The bound is an exact root at unit occupancy; rounding can leave a positive residual.
    t = brentq(closure, 0., np.nextafter(upper, np.inf) + 1e-12, xtol=1e-15)
    return M / a * np.exp(log_count - a*t)


class _Sips:
    method = "sips"

    def __init__(self, params, window):
        self.q, self.b, self.s = params
        self.limits = np.log(window)

    def _value(self, log_f, spreading=False):
        z = self.s * (np.log(self.b) + log_f)
        if spreading:
            return self.q / self.s * np.logaddexp(0., z)
        return self.q * expit(z)

    def _outside(self, log_f):
        return log_f < self.limits[0] - 2e-12 or log_f > self.limits[1] + 2e-12


def _iast_pair(f, inputs):
    positive = np.flatnonzero(f > 0)
    if len(positive) == 2:
        a, b, outside = _iast(*inputs, *f)
        return np.array([a, b]), outside
    q = np.zeros(2)
    if len(positive) == 0:
        return q, False
    i = positive[0]
    log_f = np.log(f[i])
    q[i] = inputs[i]._value(log_f)
    return q, inputs[i]._outside(log_f)


def evaluate(workflow, params, f, windows):
    """Return loadings and the relevant pure-input extrapolation flag."""
    outside = bool(np.any((f > 0) & ((f < windows[:, 0]) | (f > windows[:, 1]))))
    if workflow == "multisite_Langmuir":
        return multisite(f, params[0], params[1:3], params[3:5]), outside
    q, b = params[:, :2].T
    if workflow.startswith("EL_"):
        return q*(b*f)/(1+np.dot(b, f)), outside
    if workflow.startswith("LRC_"):
        z = (b*f)**params[:, 2]
        return q*z/(1+z.sum()), outside
    if workflow.startswith("Toth_"):
        t = params[0, 2]
        return q*(b*f)/(1+np.dot(b, f)**t)**(1/t), outside
    if workflow.startswith("BET_"):
        return bet(f, q, b, params[:, 2]), outside
    if workflow == "LV2":
        return levan(f, q, b), outside
    if workflow.startswith("dsEL_"):
        order = workflow.split("_")[1]
        if order in {"P1", "P2"}:
            return sized_langmuir(f, q, b, order), outside
        a, c = (sized_langmuir(f, q, b, k) for k in ("P1", "P2"))
        return ((a+c)/2 if order == "arithmetic" else np.sqrt(a*c)), outside
    if workflow == "IAST_S":
        return _iast_pair(f, [_Sips(p, w) for p, w in zip(params, windows)])
    # A term of each component is paired at each of the two putative site types.
    terms = params.reshape(2, 2, -1).copy()
    if workflow.endswith("_crossed"):
        terms[1] = terms[1, ::-1]
    result = np.zeros(2)
    site_extrapolated = False
    for site in range(2):
        q, b = terms[:, site, :2].T
        if workflow.startswith("DBET_"):
            result += bet(f, q, b, terms[:, site, 2])
        elif workflow.startswith("DSL_"):
            result += q*(b*f)/(1+np.dot(b, f))
        elif workflow.startswith("SEI_"):
            result += sized_langmuir(f, q, b, "P1")
        elif workflow.startswith("SIAST_"):
            inputs = [FittedPure("langmuir", (q[i], b[i]), *windows[i]) for i in range(2)]
            mixture, extra = _iast_pair(f, inputs)
            result += mixture
            site_extrapolated |= extra
        else:
            raise ValueError(f"unknown site model {workflow}")
    return result, (site_extrapolated if workflow.startswith("SIAST_") else outside)
