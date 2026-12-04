"""Pure-component isotherm fits with a temperature term, for the Langmuir and dual-site Langmuir forms.

Each affinity follows b(T) = b0 exp(-dU / (R T)). The fit uses the equal form
b(T) = b_ref exp(u (T_ref / T - 1)) with dU = -u R T_ref. The saturation capacities do not
change with temperature. One fit uses the isotherms of all temperatures. It gives the
parameters at each temperature, also at a temperature that has no data.

Only the workflows in ``IDS`` have this fit. Their pure-component isotherms are Langmuir or dual-site
Langmuir isotherms. The other models of the package have no temperature term here.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from ._cohort_equations import _iast_pair, evaluate
from ._cohort_fit import _solve, _unary, free, place, stronger
from .models import FittedPure

R = 8.314462618                       # J/(mol K)
LANGMUIR = frozenset({"EL_free", "dsEL_P1", "dsEL_P2", "dsEL_arithmetic", "dsEL_geometric", "LV2", "IAST_L"})
LANGMUIR_COMMON = frozenset({"EL_common"})
DSL_FREE = frozenset({"DSL_free_aligned", "DSL_free_crossed", "SEI_DSL_aligned", "SEI_DSL_crossed",
                      "SIAST_DSL_aligned", "SIAST_DSL_crossed", "IAST_DSL"})
DSL_COMMON = frozenset({"DSL_common_aligned", "DSL_common_crossed", "DSL_common_EES"})
DSL_SEQUENTIAL = frozenset({"DSL_sequential_EES", "DSL_sequential_PP", "DSL_sequential_PN"})
IDS = LANGMUIR | LANGMUIR_COMMON | DSL_FREE | DSL_COMMON | DSL_SEQUENTIAL
_T_TOL = 1e-5


def data_key(curves):
    """Hashable pure-component data of the two gases: for each gas a tuple of (T, fugacities, loadings), sorted by T."""
    if len(curves) != 2:
        raise ValueError("two pure-component isotherm sets are required")
    packed = []
    for curve in curves:
        gas = []
        for temperature in sorted(curve):
            f, q = (np.asarray(v, dtype=float) for v in curve[temperature])
            if f.ndim != 1 or f.shape != q.shape or not (np.isfinite(f).all() and np.isfinite(q).all()):
                raise ValueError("pure-component data must be paired, finite, one-dimensional arrays")
            if np.any(f < 0) or np.any(q < 0):
                raise ValueError("nonnegative fugacities and absolute loadings are required")
            keep = f > 0
            if len(np.unique(f[keep])) < 2 or not np.any(q[keep] > 0):
                raise ValueError(f"insufficient positive-pressure pure-component data at {temperature} K")
            order = np.argsort(f[keep], kind="stable")
            gas.append((float(temperature), tuple(f[keep][order]), tuple(q[keep][order])))
        if len(gas) < 2:
            raise ValueError("A fit with a temperature term needs pure-component isotherms at two temperatures or more for each gas")
        packed.append(tuple(gas))
    return tuple(packed)


def _reference(key):
    temperatures = sorted({t for gas in key for t, _, _ in gas})
    return temperatures[len(temperatures) // 2]


def _affinity(b_ref, u, t_ref, temperature):
    return b_ref * np.exp(u * (t_ref / temperature - 1.0))


def _residual(kind, gas, t_ref, reference, energy):
    """Scaled deviations of one gas. ``reference`` is (q, b) or (q, b, q, b) at t_ref; ``energy`` is u for each site."""
    parts = []
    for temperature, f, q in gas:
        f, q = np.asarray(f), np.asarray(q)
        p = np.array(reference, dtype=float)
        p[1::2] = _affinity(p[1::2], np.asarray(energy), t_ref, temperature)
        parts.append((_unary(kind, f, p) - q) / np.linalg.norm(q))
    return np.concatenate(parts)


def _scale(*gases):
    """The largest loading of the data. The fit keeps each capacity between 0.001 and 1000 times this value.

    A capacity outside this range has no support in the data: it gives a site without loading, or a site
    that is only a linear term.
    """
    return float(np.sqrt(np.prod([max(max(q) for _, _, q in gas) for gas in gases])) if len(gases) > 1
                 else max(max(q) for _, _, q in gases[0]))


def _start(kind, gas, t_ref):
    """Starting values of one gas from the fits at each temperature: (q, b_ref, u) for each site."""
    x = np.array([t_ref / temperature - 1.0 for temperature, _, _ in gas])
    each = np.array([free(kind, (f, q), 1.0) for _, f, q in gas])         # rows: temperatures
    sites = []
    for k in range(0, each.shape[1], 2):
        capacity = float(np.exp(np.mean(np.log(each[:, k]))))
        slope, intercept = np.polyfit(x, np.log(each[:, k + 1]), 1)
        sites.append((capacity, float(np.exp(intercept)), float(np.clip(slope, 0.5, 60.0))))
    return sites


@lru_cache(maxsize=64)
def _free(kind, gas, t_ref):
    """Independent fit of one gas. Returns (reference parameters at t_ref, u for each site)."""
    sites = _start(kind, gas, t_ref)
    scale = _scale(gas)
    if kind == "L":
        (q, b, u), = sites
        z = _solve(lambda v: _residual(kind, gas, t_ref, [v[0] * scale, v[1]], v[2:]), [q / scale, b, u], "cbu", 1.0,
                   [[q / scale, b, e] for e in (8.0, 20.0)])
        return np.array([z[0] * scale, z[1]]), z[2:]
    (qa, ba, ua), (qb, bb, ub) = sites
    qa, qb = qa / scale, qb / scale
    start = [qa, ba, ua, qb, bb, ub]
    extra = [[qa, ba, e1, qb, bb, e2] for e1, e2 in ((16.0, 10.0), (12.0, 12.0), (22.0, 7.0))]
    extra.append([.5 * (qa + qb), ba, 14.0, .5 * (qa + qb), bb, 9.0])
    z = _solve(lambda v: _residual(kind, gas, t_ref, v[[0, 1, 3, 4]] * [scale, 1, scale, 1], v[[2, 5]]),
               start, "cbucbu", 1.0, extra)
    reference, energy = z[[0, 1, 3, 4]] * [scale, 1, scale, 1], z[[2, 5]]
    if reference[1] < reference[3]:                 # the first site has the larger affinity at t_ref
        reference, energy = reference[[2, 3, 0, 1]], energy[::-1]
    return reference, energy


@lru_cache(maxsize=64)
def _fit(workflow, key):
    """Reference parameters and u of the two gases for a workflow: arrays of shape (2, n) and (2, sites)."""
    t_ref = _reference(key)
    kind = "L" if workflow in LANGMUIR | LANGMUIR_COMMON else "DSL"
    (p, up), (r, ur) = (_free(kind, gas, t_ref) for gas in key)
    if workflow in LANGMUIR | DSL_FREE:
        return t_ref, np.array([p, r]), np.array([up, ur])
    if workflow in DSL_SEQUENTIAL:
        # The DSL of the stronger gas first. Then the other gas: a Langmuir isotherm with the total capacity
        # of the stronger gas, and one affinity with one energy (Nguyen et al. 2022).
        k = stronger([p, r])
        d, ud = ((p, up), (r, ur))[k]
        total = d[0] + d[2]
        gas = key[1 - k]
        (q_l, b_l), u_l = _free("L", gas, t_ref)
        z = _solve(lambda v: _residual("L", gas, t_ref, [total, v[0]], v[1:]), [q_l * b_l / total, u_l[0]], "bu", 1.0,
                   [[b_l, u_l[0]]])
        reference, energy = [None, None], [None, None]
        reference[k], energy[k] = d, ud
        reference[1 - k], energy[1 - k] = place(workflow.split("_")[-1], d, z[0]), [z[1], z[1]]
        return t_ref, np.array(reference, dtype=float), np.array(energy, dtype=float)

    def residual(reference, energy):
        return np.concatenate([_residual(kind, gas, t_ref, reference[i], energy[i]) for i, gas in enumerate(key)])

    scale = _scale(*key)
    if workflow in LANGMUIR_COMMON:
        def unpack(z):
            return [[z[0] * scale, z[1]], [z[0] * scale, z[3]]], [z[[2]], z[[4]]]
        start, types = [np.sqrt(p[0] * r[0]) / scale, p[1], up[0], r[1], ur[0]], "cbubu"
    else:
        # Sites as in the fit at one temperature: gas 1 has (c1, high) and (c2, low). Gas 2 has the same
        # capacities in the same order (aligned) or in the opposite order (crossed). EES: one affinity for gas 2.
        crossed, ees = workflow.endswith("_crossed"), workflow.endswith("_EES")
        capacities = np.sqrt(p[[0, 2]] * (r[[2, 0]] if crossed else r[[0, 2]])) / scale
        gap = lambda v: max(v[1] - v[3], 1e-9)
        start, types = [*capacities, p[3], gap(p), r[3], *up], "ccbbbuu"
        if ees:
            start, types = start + [float(np.mean(ur))], types + "u"
        else:
            start, types = start + [gap(r), *ur], types + "buu"

        def unpack(z):
            c1, c2, low1, gap1, low2, high_u1, low_u1 = z[:7]
            c1, c2 = c1 * scale, c2 * scale
            a, b = (c2, c1) if crossed else (c1, c2)
            first = [c1, low1 + gap1, c2, low1]
            if ees:
                return [first, [a, low2, b, low2]], [[high_u1, low_u1], [z[7], z[7]]]
            return [first, [a, low2 + z[7], b, low2]], [[high_u1, low_u1], [z[8], z[9]]]
    reference, energy = unpack(_solve(lambda v: residual(*unpack(v)), start, types, 1.0))
    return t_ref, np.array(reference, dtype=float), np.array(energy, dtype=float)


@dataclass(frozen=True)
class TemperatureModel:
    """A workflow whose pure-component isotherms have a temperature term. Call ``at(T)`` for the model at one temperature."""

    workflow: str
    t_ref: float
    reference: np.ndarray          # for each gas: (q, b_ref) or (q, b_ref, q, b_ref)
    energy: np.ndarray             # for each gas and site: u = -dU / (R t_ref)
    ranges: tuple                  # for each gas: ((T, f_min, f_max), ...)

    def delta_u(self):
        """dU of each gas and site in kJ/mol."""
        return -self.energy * R * self.t_ref / 1000.0

    def parameters(self, temperature):
        """Parameters of the two gases at one temperature, in the layout of the fits at one temperature."""
        p = np.array(self.reference, dtype=float)
        p[:, 1::2] = _affinity(p[:, 1::2], self.energy, self.t_ref, float(temperature))
        return p

    def measured(self, temperature):
        """For each gas: does it have pure-component data at this temperature?"""
        return [any(abs(t - temperature) <= _T_TOL for t, _, _ in gas) for gas in self.ranges]

    def windows(self, temperature):
        """Fugacity range of the pure-component data of each gas: at this temperature, or the range that all temperatures share."""
        found = []
        for gas in self.ranges:
            here = [(lo, hi) for t, lo, hi in gas if abs(t - temperature) <= _T_TOL]
            if here:
                found.append(here[0])
                continue
            lo, hi = max(lo for _, lo, _ in gas), min(hi for _, _, hi in gas)
            found.append((lo, hi) if hi > lo else (min(lo for _, lo, _ in gas), max(hi for _, _, hi in gas)))
        return np.asarray(found, dtype=float)

    def at(self, temperature):
        temperature = float(temperature)
        if not (np.isfinite(temperature) and temperature > 0):
            raise ValueError("the temperature must be positive")
        params, windows = self.parameters(temperature), self.windows(temperature)
        method = "langmuir" if params.shape[1] == 2 else "dsl"

        def model(partial_f_bar):
            f = np.asarray(partial_f_bar, dtype=float)
            if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
                raise ValueError("provide two finite nonnegative component fugacities in bar")
            with np.errstate(over="ignore", invalid="ignore", under="ignore"):
                if self.workflow in ("IAST_L", "IAST_DSL"):
                    q, outside = _iast_pair(f, [FittedPure(method, tuple(p), *w) for p, w in zip(params, windows)])
                else:
                    q, outside = evaluate(self.workflow, params, f, windows)
            q = np.asarray(q, dtype=float)
            if np.isfinite(q).all() and np.any(q < 0):
                raise ValueError(f"{self.workflow} gives a negative loading at this state")
            return float(q[0]), float(q[1]), bool(outside)
        return model


def train(workflow, curves):
    """Fit the pure-component isotherms of the two gases at all their temperatures.

    ``curves`` has, for each gas, a mapping from temperature (K) to (fugacity in bar, absolute
    loading in mol/kg). The two gases do not need the same temperatures.
    """
    if workflow not in IDS:
        raise ValueError(f"{workflow!r} has no pure-component isotherm with a temperature term")
    key = data_key(curves)
    t_ref, reference, energy = _fit(workflow, key)
    reference, energy = np.array(reference, copy=True), np.array(energy, copy=True)
    reference.setflags(write=False)
    energy.setflags(write=False)
    ranges = tuple(tuple((t, f[0], f[-1]) for t, f, _ in gas) for gas in key)
    return TemperatureModel(workflow, t_ref, reference, energy, ranges)
