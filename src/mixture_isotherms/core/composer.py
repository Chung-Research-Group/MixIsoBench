"""Composed workflows: a pure-component isotherm for each gas, a mixture rule and a fit.

A composed workflow has an ID with five parts. A hyphen separates the parts:

    C-<rule>-<pure-component isotherm of gas 1>-<pure-component isotherm of gas 2>-<fit>

For example, C-IAST-DSL-L-free is IAST with a dual-site Langmuir fit of gas 1 and a Langmuir fit of gas 2.
Each gas is fitted alone with the same pure-component fits as the registered workflows (see ``_cohort_fit.free``).

A combination that is equal to a registered workflow resolves to that workflow. For example,
C-IAST-DSL-DSL-free is IAST_DSL, and C-EXT-L-L-consistent is EL_common. Thus, only new combinations get
a composed ID.

Rules:

* IAST: ideal adsorbed solution theory with any two pure-component isotherms. A tabulated isotherm uses the pure
  data as a table, as IAST_tabulated does.
* EXT: the competitive extension of the Langmuir and Sips isotherms,
  q_i = q_si u_i / (1 + u_1 + u_2) with u_i = (b_i f_i)^n_i, and n_i = 1 for a Langmuir isotherm.
  With the fit "consistent", one joint fit of both gases gives q_s1/n_1 = q_s2/n_2. Then
  dq_1/dln f_2 = dq_2/dln f_1, and the loadings satisfy the Gibbs adsorption equation.
* EDSL and SIAST with the site pairings of the registry. All these combinations are registered workflows.

The composed workflows are not in workflows.csv. They do not enter the consensus of the workbench
unless the user includes them (see ``web.Session.report``).
"""

from dataclasses import dataclass

import numpy as np

from ._cohort_equations import _Sips, _iast_pair
from ._cohort_fit import _solve, _unary, data_key, free
from .models import FittedPure, fit_pure


PREFIX = "C"
PURE = {"L": "Langmuir", "DSL": "Dual-site Langmuir", "S": "Sips", "T": "Toth", "tab": "Tabulated pure-component data"}
FITS = {
    "free": "Each gas fitted alone",
    "consistent": "One joint fit with q1/n1 = q2/n2",
    "joint": "One joint fit with shared site capacities",
    "sequential": "Dual-site Langmuir of the stronger gas, then the affinity of the other gas",
}
RULES = {
    "IAST": {"label": "Ideal adsorbed solution theory (IAST)", "pure": ("L", "DSL", "S", "T", "tab"),
             "fits": ("free",), "template": "IAST_DSL"},
    "EXT": {"label": "Competitive Langmuir or Sips (extended Langmuir, LRC)", "pure": ("L", "S"),
            "fits": ("free", "consistent"), "template": "LRC_free"},
    "EDSL_aligned": {"label": "Extended dual-site Langmuir, aligned sites", "pure": ("DSL",),
                     "fits": ("free", "joint"), "template": "DSL_free_aligned"},
    "EDSL_crossed": {"label": "Extended dual-site Langmuir, crossed sites", "pure": ("DSL",),
                     "fits": ("free", "joint"), "template": "DSL_free_crossed"},
    "EDSL_EES": {"label": "Extended dual-site Langmuir, equal energy sites (EES)", "pure": ("DSL",),
                 "fits": ("joint", "sequential"), "template": "DSL_common_EES"},
    "EDSL_PP": {"label": "Extended dual-site Langmuir, perfect positive (PP)", "pure": ("DSL",),
                "fits": ("sequential",), "template": "DSL_sequential_PP"},
    "EDSL_PN": {"label": "Extended dual-site Langmuir, perfect negative (PN)", "pure": ("DSL",),
                "fits": ("sequential",), "template": "DSL_sequential_PN"},
    "SIAST_aligned": {"label": "Segregated IAST, aligned sites", "pure": ("DSL",), "fits": ("free",),
                      "template": "SIAST_DSL_aligned"},
    "SIAST_crossed": {"label": "Segregated IAST, crossed sites", "pure": ("DSL",), "fits": ("free",),
                      "template": "SIAST_DSL_crossed"},
}
# Combinations that are registered workflows.
REGISTERED = {
    ("IAST", "L", "L", "free"): "IAST_L",
    ("IAST", "DSL", "DSL", "free"): "IAST_DSL",
    ("IAST", "S", "S", "free"): "IAST_S",
    ("IAST", "T", "T", "free"): "IAST_T",
    ("IAST", "tab", "tab", "free"): "IAST_tabulated",
    ("EXT", "L", "L", "free"): "EL_free",
    ("EXT", "L", "L", "consistent"): "EL_common",
    ("EXT", "S", "S", "free"): "LRC_free",
    ("EXT", "S", "S", "consistent"): "LRC_consistent",
    ("EDSL_aligned", "DSL", "DSL", "free"): "DSL_free_aligned",
    ("EDSL_aligned", "DSL", "DSL", "joint"): "DSL_common_aligned",
    ("EDSL_crossed", "DSL", "DSL", "free"): "DSL_free_crossed",
    ("EDSL_crossed", "DSL", "DSL", "joint"): "DSL_common_crossed",
    ("EDSL_EES", "DSL", "DSL", "joint"): "DSL_common_EES",
    ("EDSL_EES", "DSL", "DSL", "sequential"): "DSL_sequential_EES",
    ("EDSL_PP", "DSL", "DSL", "sequential"): "DSL_sequential_PP",
    ("EDSL_PN", "DSL", "DSL", "sequential"): "DSL_sequential_PN",
    ("SIAST_aligned", "DSL", "DSL", "free"): "SIAST_DSL_aligned",
    ("SIAST_crossed", "DSL", "DSL", "free"): "SIAST_DSL_crossed",
}
IDS = frozenset()       # The IDs are made on request; see ``resolve``.


def options():
    """The parts that a user can combine, for the workbench."""
    return {
        "pure": [{"key": k, "label": v} for k, v in PURE.items()],
        "fits": [{"key": k, "label": v} for k, v in FITS.items()],
        "rules": [{"key": k, "label": r["label"], "pure": list(r["pure"]), "fits": list(r["fits"])}
                  for k, r in RULES.items()],
    }


def is_composed(key):
    return isinstance(key, str) and key.startswith(PREFIX + "-")


def check(rule, pure_1, pure_2, fit):
    """Raise ValueError if the parts do not make a workflow."""
    if rule not in RULES:
        raise ValueError(f"Unknown mixture rule {rule!r}. Use one of: {', '.join(RULES)}.")
    allowed = RULES[rule]
    for gas, pure in enumerate((pure_1, pure_2), start=1):
        if pure not in PURE:
            raise ValueError(f"Unknown pure-component isotherm {pure!r} for gas {gas}. Use one of: {', '.join(PURE)}.")
        if pure not in allowed["pure"]:
            raise ValueError(f"The rule {rule} needs a pure-component isotherm of {', '.join(allowed['pure'])} for each gas.")
    if fit not in allowed["fits"]:
        raise ValueError(f"The rule {rule} has the fits {', '.join(allowed['fits'])}.")


def parse(key):
    """(rule, pure_1, pure_2, fit) of a composed ID."""
    parts = key.split("-")
    if len(parts) != 5 or parts[0] != PREFIX:
        raise ValueError(f"A composed workflow ID has the form C-<rule>-<pure 1>-<pure 2>-<fit>, not {key!r}.")
    check(*parts[1:])
    return tuple(parts[1:])


def resolve(rule, pure_1, pure_2, fit):
    """The workflow ID of a combination, and True if it is a registered workflow."""
    check(rule, pure_1, pure_2, fit)
    registered = REGISTERED.get((rule, pure_1, pure_2, fit))
    if registered:
        return registered, True
    return "-".join((PREFIX, rule, pure_1, pure_2, fit)), False


def registry_row(key, template):
    """A registry row for a composed workflow, made from the row of the registered template workflow.

    The row has the model family and model of the template. The fit field gives the combination.
    """
    rule, pure_1, pure_2, fit = parse(key)
    row = dict(template)
    pure = f"{PURE[pure_1]} (gas 1), {PURE[pure_2]} (gas 2)"
    row.update({
        "workflow": key, "row": "", "composed": "true", "fit": f"{FITS[fit]}; {pure}", "pure_input": pure,
        "binary_calibration": "false", "user_data_status": "portable_model_form",
        "provenance": f"Composed in MixIsoBench: {RULES[rule]['label']} with {pure}. {FITS[fit]}.",
    })
    return row


@dataclass(frozen=True)
class ComposedModel:
    """A trained composed workflow. Call it with the two component fugacities in bar."""
    workflow: str
    pure: tuple                 # the pure-component isotherm of each gas (L, DSL, S, T or tab)
    parameters: tuple           # the parameters of each gas
    windows: np.ndarray         # the positive fugacity range of the pure-component data of each gas (bar)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("provide two finite nonnegative component fugacities in bar")
        rule = parse(self.workflow)[0]
        with np.errstate(over="ignore", invalid="ignore", under="ignore", divide="ignore"):
            if rule == "IAST":
                inputs = [_pure_object(k, p, w) for k, p, w in zip(self.pure, self.parameters, self.windows)]
                present = np.flatnonzero(f > 0)
                if len(present) == 1 and self.pure[present[0]] == "tab" and f[present[0]] > inputs[present[0]].f_max:
                    return float("nan"), float("nan"), True      # as IAST_tabulated: no value past the last point
                q, outside = _iast_pair(f, inputs)
            else:
                q = _competitive(f, self.parameters)
                outside = bool(np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1]))))
        if not np.isfinite(q).all() and outside:
            return float("nan"), float("nan"), True      # a tabulated isotherm has no value past its last point
        if not np.isfinite(q).all() or np.any(q < 0):
            raise ValueError(f"{self.workflow} gives a nonfinite or negative loading at this state")
        return float(q[0]), float(q[1]), bool(outside)


def _pure_object(kind, p, window):
    if kind == "S":
        return _Sips(p, window)
    if kind == "tab":
        return p
    method = {"L": "langmuir", "DSL": "dsl", "T": "toth"}[kind]
    return FittedPure(method, tuple(p), *window)


def _competitive(f, parameters):
    q = np.array([p[0] for p in parameters])
    with np.errstate(divide="ignore"):
        log_u = np.array([p[2] * (np.log(p[1]) + np.log(v)) if v > 0 else -np.inf
                          for p, v in zip(parameters, f)])
    if not np.any(np.isfinite(log_u)):
        return np.zeros(2)
    denominator = np.logaddexp(0., np.logaddexp(*log_u))
    return q * np.exp(log_u - denominator)


def _ext_parameters(kind, p):
    """(q, b, n) of a Langmuir or Sips fit."""
    return (float(p[0]), float(p[1]), 1.0 if kind == "L" else float(p[2]))


def _consistent(kinds, key, independent, limit):
    """One joint fit of both gases with q_s1/n_1 = q_s2/n_2 (the value z below)."""
    p = [_ext_parameters(k, v) for k, v in zip(kinds, independent)]
    types, start = "q", [float(np.sqrt(p[0][0] / p[0][2] * p[1][0] / p[1][2]))]
    for kind, v in zip(kinds, p):
        types += "b" if kind == "L" else "bs"
        start += [v[1]] if kind == "L" else [v[1], v[2]]

    def unpack(z):
        out, i = [], 1
        for kind in kinds:
            if kind == "L":
                out.append((z[0], z[i], 1.0))
                i += 1
            else:
                out.append((z[0] * z[i + 1], z[i], z[i + 1]))
                i += 2
        return out

    def residual(z):
        parts = []
        for (f, q), (cap, b, n) in zip(key, unpack(z)):
            f, q = np.asarray(f), np.asarray(q)
            parts.append((_unary("S", f, [cap, b, n]) - q) / np.linalg.norm(q))
        return np.concatenate(parts)

    return tuple(unpack(_solve(residual, start, types, limit)))


def train(workflow, pure, calibration=None):
    """Fit the pure-component isotherms of a composed workflow and return a callable.

    ``pure`` holds (fugacity_bar, absolute_loading_mol_kg) of each gas at one temperature. A composed
    workflow uses no binary data.
    """
    rule, pure_1, pure_2, fit = parse(workflow)
    if REGISTERED.get((rule, pure_1, pure_2, fit)):
        raise ValueError(f"{workflow} is the registered workflow {REGISTERED[rule, pure_1, pure_2, fit]}")
    return _train(workflow, pure)


def _train(workflow, pure):
    # Also for an ID that equals a registered workflow: the tests compare the two.
    rule, pure_1, pure_2, fit = workflow.split("-")[1:]
    check(rule, pure_1, pure_2, fit)
    if rule not in ("IAST", "EXT"):
        raise ValueError(f"The rule {rule} has only registered workflows")
    key = data_key(pure)
    kinds = (pure_1, pure_2)
    limit = .95 / max(max(f) for f, _ in key)
    windows = np.asarray([(f[0], f[-1]) for f, _ in key], dtype=float)
    fitted = []
    for kind, (f, q) in zip(kinds, key):
        if kind == "tab":
            fitted.append(fit_pure("interpolated", f, q))
        else:
            fitted.append(tuple(float(v) for v in free(kind, (f, q), limit)))
    if rule == "EXT":
        fitted = (_consistent(kinds, key, fitted, limit) if fit == "consistent"
                  else tuple(_ext_parameters(k, p) for k, p in zip(kinds, fitted)))
    windows.setflags(write=False)
    return ComposedModel(workflow, kinds, tuple(fitted), windows)
