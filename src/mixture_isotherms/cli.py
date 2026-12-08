"""Fit binary adsorption models to two pure-component isotherms and evaluate supplied states."""

import argparse
from bisect import bisect_left, bisect_right
import csv
import io
import json
from contextlib import contextmanager
import math
import sys
from tempfile import NamedTemporaryFile
from importlib import import_module
from pathlib import Path

import numpy as np

from . import __version__
from .core import aif, composer, heatfit, model_inputs as supplied, temperature
from .core.models import fit_pure, predict
from .multilayer.gbet_input import read_conditions as read_gbet_conditions
from .core.registry import FAMILIES, numbered_workflows
from .langmuir.cohort import SATURATION_IDS


ROUTES = {
    "DSL_free_aligned": ("dsl", "edsl_aligned"),
    "DSL_free_crossed": ("dsl", "edsl_crossed"),
    "IAST_L": ("langmuir", "iast"),
    "IAST_DSL": ("dsl", "iast"),
    "IAST_T": ("toth", "iast"),
    "IAST_T_generalized": ("toth_wide", "iast"),
    "IAST_tabulated": ("interpolated", "iast"),
}
CONTROL = "IAST_tabulated"
# These workflows take the pure-component isotherms as tables. They fit no equation to the pure-component data, thus their
# pure-component limit has no fit error and is not a reference for the pure-component fit error of other workflows.
TABULATED_PURE = frozenset({CONTROL, "Cook_Basmadjian"})
CHEN = {"Chen_gL_predictive", "Chen_gL"}
# Modules that train registered workflows, as dotted paths below this package. Each has IDS and train.
PROVIDER_MODULES = ("lattice.vacancy", "langmuir.cohort", "adsorbed_solution.activity",
                    "adsorbed_solution.literature", "langmuir.heterogeneous", "adsorbed_solution.sochard",
                    "adsorbed_solution.vemc", "lattice.zeolite_models", "lattice.ustinov_cavity",
                    "adsorbed_solution.msam_fit", "equal_loading.cook_basmadjian", "langmuir.sips_henry",
                    "multilayer.wilkins_prediction", "adsorbed_solution.unilan", "surface_eos.surface_eos",
                    "adsorbed_solution.fastias", "adsorbed_solution.iast_freundlich", "adsorbed_solution.kaul",
                    "adsorbed_solution.frey_rodrigues", "adsorbed_solution.tarafder_mazzotti",
                    "adsorbed_solution.franses", "surface_eos.nitta_mobile", "equal_loading.kidnay_myers",
                    "multilayer.huttig", "langmuir.jovanovic_mixture", "multilayer.jaroniec_associates",
                    "langmuir.marczewski", "lattice.ruthven_wong", "lattice.osmotic", "lattice.lee_lattice",
                    "equal_loading.masukawa", "adsorbed_solution.rast_hildebrand",
                    "adsorbed_solution.iast_modified_gamba", "adsorbed_solution.ilic_quadratic",
                    "adsorbed_solution.moon_tien", "lattice.martinez_basmadjian", "multilayer.garbacz_bilayer",
                    "adsorbed_solution.kmer_1d", "adsorbed_solution.rudzinski_pt",
                    "langmuir.jaroniec_rudzinski", "surface_eos.nakahara", "adsorbed_solution.dubinin_mixture")
CAMT = {"CAMT_GM", "CAMT_AM"}
# Absolute tolerances for temperatures shared across input files and for detecting overlapping observations.
T_TOL_K = 1e-5
P_TOL_BAR = 1e-6
Y_TOL = 1e-7
QUANTITIES = ("q1", "q2", "q_total")
REFERENCE = {q: f"{q}_ref_mol_kg" for q in QUANTITIES}
STATE_FIELDS = ["state_id", "design_id", "step", "cell", "T_K", "P_bar_abs", "y1"]
PREDICTION_FIELDS = [
    *STATE_FIELDS, "material", "component_1", "component_2", "workflow", "scope", "site_capacity_mol_kg", "vacancy_capacity_mol_kg",
    "status", "detail", "n_binary_states_supplied", "area_ratio_1", "area_ratio_2", "outside_pure_range",
    *(f"{q}_pred_mol_kg" for q in QUANTITIES),
    *REFERENCE.values(), "total_reference_source", "x1_pred", "x2_pred",
    *(f"{q}_{metric}" for q in QUANTITIES for metric in ("error_mol_kg", "abs_error_mol_kg", "abs_pct_error")),
    "wilkins_pure_models", "wilkins_pairing", "wilkins_selection_basis", "wilkins_pure_basis", "wilkins_candidates",
    "wilkins_q1_min_mol_kg", "wilkins_q1_max_mol_kg", "wilkins_q2_min_mol_kg", "wilkins_q2_max_mol_kg",
]


def providers():
    available = {}
    for name in PROVIDER_MODULES:
        module_name = f"{__package__}.{name}"
        try:
            mod = import_module(module_name)
        except ModuleNotFoundError as exc:
            if exc.name != module_name:
                raise
            continue
        for key in mod.IDS:
            if key in available or key in ROUTES:
                raise RuntimeError(f"Duplicate workflow implementation: {key}")
            available[key] = mod
    return available


def catalog(available=None):
    if available is None:
        available = providers()
    registry = numbered_workflows()
    for key, row in registry.items():
        row["area_ratios_required"] = str(key in CHEN).lower()
        row["model_inputs_required"] = str(key in supplied.REQUIRED).lower()
        row["vle_required"] = str(key == "gBET_VLE").lower()
        row["uniquac_structure_required"] = str(key == "RAST_T_Sochard_UNIQUAC").lower()
        row["vacancy_capacity_required"] = str(key == "RAST_DSL_SPD_aNRTL").lower()
        if key == supplied.WILKINS:
            row["user_data_status"] = "adaptive_selection"
        elif key == "gBET_VLE":
            row["user_data_status"] = "supplied_parameters_and_vle"
        elif key in ROUTES or key in available:
            row["user_data_status"] = (
                "portable_binary_fit" if row["binary_calibration"].lower() == "true" else "portable_model_form"
            )
        elif row["binary_calibration"].lower() == "true":
            row["user_data_status"] = "binary_calibration_not_implemented"
        else:
            row["user_data_status"] = "paper_replay_only"
    registry[CONTROL] = {
        "workflow": CONTROL, "row": "", "model_family": "Adsorbed solution theories",
        "model_form": "Ideal adsorbed solution theory (IAST)", "fit": "Tabulated pure-component inputs",
        "binary_calibration": "false", "area_ratios_required": "false", "user_data_status": "additional_control",
        "pure_input": "Tabulated pure-component isotherms", "assignment": "none", "observable": "loadings",
        "nonideality": "none", "heterogeneity": "none", "size_effect": "none",
        "site_capacity_required": "false", "vacancy_capacity_required": "false", "vle_required": "false", "uniquac_structure_required": "false", "model_inputs_required": "false", "origin_year": "1965", "origin_authors": "Myers & Prausnitz",
        "origin_role": "IAST mixture model", "origin_url": "https://doi.org/10.1002/aic.690110125",
        "source_urls": "https://doi.org/10.1002/aic.690110125;https://doi.org/10.1016/j.cpc.2015.11.016",
        "provenance": "Simon, Smit and Haranczyk (2016), interpolation of tabulated pure-component isotherms for IAST.",
    }
    return registry


def write_grouped_catalog(stream, registry):
    families = {}
    for row in registry.values():
        if row["row"]:
            forms = families.setdefault(row["model_family"], {})
            forms.setdefault(row["model_form"], []).append(row)
    n_workflows = sum(bool(r["row"]) for r in registry.values())
    print(f"{n_workflows} numbered workflows in {len(families)} model families", file=stream)
    print("[binary] binary calibration, [areas] molecular area ratios, [capacity] shared sites, "
          "[vacancy] vacant-surface capacity, [VLE] supplied gBET parameters and vapor–liquid dew points, "
          "[UNIQUAC] molecular volume and surface parameters, [inputs] temperature-specific model parameters.", file=stream)
    for family in FAMILIES:
        if family not in families:
            continue
        print(f"\n{family}", file=stream)
        for form, rows in families[family].items():
            print(f"  {form}", file=stream)
            for row in rows:
                details = row["fit"]
                for field, tag in (("binary_calibration", "binary"), ("area_ratios_required", "areas"),
                                   ("site_capacity_required", "capacity"), ("vacancy_capacity_required", "vacancy"),
                                   ("vle_required", "VLE"), ("uniquac_structure_required", "UNIQUAC"),
                                   ("model_inputs_required", "inputs")):
                    if row[field] == "true":
                        details += f"  [{tag}]"
                if row["observable"] == "adsorbed_composition":
                    details += "  [composition only]"
                print(f"    {row['row']}. {row['workflow']}  |  {details}", file=stream)
    if CONTROL in registry:
        print("\nAdditional control (outside the numbered catalogue)", file=stream)
        print(f"    {CONTROL}  |  {registry[CONTROL]['fit']}", file=stream)


def read_table(path, required):
    text = path.read_text(encoding="utf-8-sig")
    if aif.is_aif(text):
        # An Adsorption Information File: one pure-component isotherm, or the states of a binary mixture.
        try:
            text = (aif.pure_table(text) if "f_bar" in required else aif.states_table(text))[0]
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from None
    with io.StringIO(text, newline="") as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames or []
        if len(names) != len(set(names)):
            raise ValueError(f"{path}: duplicate CSV column names")
        missing = set(required) - set(names)
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        rows = []
        for row in reader:
            if None in row:
                raise ValueError(f"{path}:{reader.line_num}: unexpected extra data columns")
            rows.append((reader.line_num, {k: (v or "").strip() for k, v in row.items()}))
    if not rows:
        raise ValueError(f"{path}: no data rows")
    return rows


def number(row, name, path, line, *, low=0.0, positive=False, high=None):
    try:
        value = float(row.get(name, ""))
    except ValueError:
        raise ValueError(f"{path}:{line}: {name} must be numeric") from None
    if not math.isfinite(value) or value < low or (positive and value <= low) or (high is not None and value > high):
        raise ValueError(f"{path}:{line}: {name} out of range ({value})")
    return value


def pure_input(path):
    rows = read_table(path, ("T_K", "f_bar", "q_mol_kg"))
    curves = {}
    for line, row in rows:
        temp = number(row, "T_K", path, line, positive=True)
        fugacity = number(row, "f_bar", path, line)
        loading = number(row, "q_mol_kg", path, line)
        f, q = curves.setdefault(temp, ([], []))
        f.append(fugacity)
        q.append(loading)
    labels = {}
    for field in ("material", "component"):
        unique = {row[field] for _, row in rows if row.get(field)}
        if len(unique) > 1:
            raise ValueError(f"{path}: use one {field} per pure-component isotherm file")
        labels[field] = next(iter(unique), "")
    return curves, labels


def states_input(path, labels):
    rows = []
    for line, row in read_table(path, ("T_K", "P_bar_abs", "y1")):
        for field in ("material", "component_1", "component_2"):
            value = row.get(field, "")
            if value and labels[field] and labels[field] != value:
                raise ValueError(f"{path}:{line}: {field} differs between inputs")
            if value:
                labels[field] = value
        state = {k: row.get(k, "") for k in STATE_FIELDS}
        state["state_id"] = state["state_id"] or str(len(rows) + 1)
        state["T_K"] = number(row, "T_K", path, line, positive=True)
        state["P_bar_abs"] = number(row, "P_bar_abs", path, line)
        state["y1"] = number(row, "y1", path, line, high=1.0)
        for key in REFERENCE.values():
            if row.get(key):
                state[key] = number(row, key, path, line)
        if REFERENCE["q_total"] in state:
            state["total_reference_source"] = "provided"
        elif REFERENCE["q1"] in state and REFERENCE["q2"] in state:
            state[REFERENCE["q_total"]] = state[REFERENCE["q1"]] + state[REFERENCE["q2"]]
            state["total_reference_source"] = "sum_of_components"
        rows.append(state)
    return rows


def read_saturation(path, labels):
    """Saturation fugacities from a CSV with T_K, component and f_sat_bar.

    component is the name of gas 1 or gas 2 (as in the pure-component files), or 1 or 2. Returns one
    {T_K: f_sat_bar} dict for each gas; a gas or temperature without a row keeps a fitted multilayer constant.
    """
    out = ({}, {})
    names = (labels["component_1"], labels["component_2"])
    for line, row in read_table(path, ("T_K", "component", "f_sat_bar")):
        name = row["component"]
        if name in (names[0], "1"):
            i = 0
        elif name in (names[1], "2"):
            i = 1
        else:
            raise ValueError(f"{path}:{line}: component must be {names[0]!r}, {names[1]!r}, 1 or 2")
        temp = number(row, "T_K", path, line, positive=True)
        if matching_temperature(out[i], temp) is not None:
            raise ValueError(f"{path}:{line}: a second saturation fugacity for {names[i]} at {temp:g} K")
        out[i][temp] = number(row, "f_sat_bar", path, line, positive=True)
    return out


def matching_temperature(temps, target):
    matches = [t for t in temps if abs(t-target) <= T_TOL_K]
    if len(matches) > 1:
        raise ValueError(f"More than one input temperature is within {T_TOL_K} K of {target}")
    return matches[0] if matches else None


def read_calibration(path, labels, states):
    if path is None:
        return {}
    rows = states_input(path, labels)
    by_temp = {}
    for row in rows:
        keys = [REFERENCE["q1"], REFERENCE["q2"]]
        if not all(k in row for k in keys):
            raise ValueError(f"{path}: calibration state {row['state_id']} needs both q1_ref_mol_kg and q2_ref_mol_kg")
        t, p, y = row["T_K"], row["P_bar_abs"], row["y1"]
        if not (0.0 < y < 1.0 and p > 0):
            raise ValueError(f"{path}: calibration state {row['state_id']} must be a binary mixture at positive pressure")
        by_temp.setdefault(t, []).append((p, y, row[keys[0]], row[keys[1]]))

    # Look up candidate matches by temperature and pressure before comparing composition.
    indexed = {}
    for temp, group in by_temp.items():
        data = sorted(group)
        indexed[temp] = ([r[0] for r in data], data)
    for state in states:
        t, p, y = state["T_K"], state["P_bar_abs"], state["y1"]
        for temp, (pressures, points) in indexed.items():
            if abs(t-temp) > T_TOL_K:
                continue
            first = bisect_left(pressures, p-P_TOL_BAR)
            last = bisect_right(pressures, p+P_TOL_BAR)
            if any(abs(y-pt[1]) <= Y_TOL for pt in points[first:last]):
                raise ValueError(f"Calibration overlaps evaluation state {state['state_id']} at T={t} K, P={p} bar, y1={y}; supply disjoint state files.")
    pairs = {}
    for temp, group in by_temp.items():
        pair_f = np.asarray([[p*y, p*(1-y)] for p,y,_,_ in group], dtype=float)
        pair_q = np.asarray([[qa,qb] for _,_,qa,qb in group], dtype=float)
        pairs[temp] = pair_f, pair_q
    return pairs


def select_workflows(requested, registry, has_calibration=False, available=None):
    """The workflow IDs to run. A composed ID (see core/composer.py) is added to ``registry`` and ``available``;
    a composed ID that equals a registered workflow becomes the registered ID."""
    if not requested:
        allowed = {"portable_model_form", "adaptive_selection"}
        if has_calibration:
            allowed.add("portable_binary_fit")
        return [k for k, row in registry.items() if row["row"] and row["user_data_status"] in allowed]

    if requested in (["all"], ["extended"]):
        return [k for k, row in registry.items() if row["row"]]
    if requested == ["legacy44"]:
        return [k for k, row in registry.items() if row["row"] and int(row["row"]) <= 44]
    aliases = {"all", "extended", "legacy44"}
    if aliases.intersection(requested):
        raise ValueError("Use the collection selector 'all', 'extended' or 'legacy44' by itself.")
    numbers = {row["row"]: key for key, row in registry.items() if row["row"]}
    selected = [numbers.get(value, value) for value in requested]
    selected = [add_composed(value, registry, available) if composer.is_composed(value) else value
                for value in selected]
    unknown = [value for value in selected if value not in registry]
    if unknown:
        raise ValueError(f"Unknown workflow(s) {', '.join(unknown)}. Use 'mixisobench workflows' to list IDs.")
    return list(dict.fromkeys(selected))


def add_composed(key, registry, available=None):
    """Register a composed workflow ID in ``registry`` (and ``available``). Return the ID to run."""
    rule, pure_1, pure_2, fit = composer.parse(key)
    target, registered = composer.resolve(rule, pure_1, pure_2, fit)
    if registered:
        return target
    if target not in registry:
        registry[target] = composer.registry_row(target, registry[composer.RULES[rule]["template"]])
    if available is not None:
        available[target] = composer
    return target


def wet_components(labels):
    names = (labels.get("component_1", ""), labels.get("component_2", ""))
    return any(str(v).casefold().strip() in {"water", "h2o", "h₂o", "steam", "water vapor", "water vapour"} for v in names)


def fit_mode(value):
    """The pure-component fit mode: None (each temperature), "heat" or "sites". True is "sites"."""
    if value in (None, False, "", "each"):
        return None
    if value is True:
        return "sites"
    if value in ("heat", "sites"):
        return value
    raise ValueError(f"Unknown temperature fit {value!r}; use heat or sites")


# These workflows have no fit that a heat can scale: one is fitted on an isobar and gives compositions only,
# the other uses supplied dew-point data and has no pure-component fit.
NO_TEMPERATURE_TERM = frozenset({"RAST_DSL_SPD", "gBET_VLE", "Cook_Basmadjian"}) | supplied.SUPPORTED


def has_temperature_term(mode, workflow):
    """Does this workflow have a temperature term with the pure-component fit mode ``mode``?"""
    if mode == "heat":
        return workflow not in NO_TEMPERATURE_TERM
    return mode == "sites" and workflow in temperature.IDS


def evaluate(curves, labels, states, workflows, registry, available, calibration, area_ratios,
             site_capacity=None, vacancy_capacity=None, gbet_tables=None, uniquac_volume=None, uniquac_surface=None,
             cache=None, temperature_fit=False, reference_temperature=None, equal_weights=False, model_inputs=None,
             saturation=None):
    """Yield one prediction row per state and workflow.

    Pass the same dict as cache in later calls to reuse the fitted models. It is
    valid only for the same pure-component data, calibration data, model inputs and fit options.

    temperature_fit is False, "heat" or "sites" (True is "sites").

    "heat": each workflow is fitted at reference_temperature (default: the lowest temperature
    that both gases have). One heat of adsorption for each gas then scales the fugacity at the other
    temperatures, with the steps of AIM HeatFit (see heatfit). With equal_weights the heat comes
    from ln theta and not from theta. Each workflow then gives a prediction at each temperature,
    also at a temperature without pure-component data. The workflows in NO_TEMPERATURE_TERM do not change.

    "sites": the workflows in temperature.IDS fit their pure-component isotherms at all temperatures with
    b(T) = b0 exp(-dU/(R T)) for each site. The other workflows do not change.

    saturation: one {T_K: f_sat_bar} dict for each gas (see read_saturation). The extended BET workflows
    (SATURATION_IDS) hold the multilayer constant of a gas at 1/f_sat at those temperatures instead of fitting it.
    """
    if cache is None:
        cache = {}
    mode = fit_mode(temperature_fit)
    model_inputs = model_inputs or {}
    from .multilayer.wilkins_auto import assess_pure_inputs, describe_candidates
    from .multilayer.wilkins_prediction import SelectionPending

    unary = cache.setdefault("unary", {})
    trained = cache.setdefault("trained", {})

    def fit(key, pure, binary, tag=None, isobar=None):
        if key not in ROUTES:
            if isobar is not None and binary is not None:
                on_isobar = np.isclose(binary[0].sum(axis=1), isobar, rtol=1e-8, atol=0)
                if not np.any(on_isobar):
                    raise ValueError("SPD needs binary calibration at the evaluation pressure.")
                binary = tuple(a[on_isobar] for a in binary)
            if key in CHEN:
                return available[key].train(key, pure, calibration=binary, area_ratios=area_ratios)
            if key in CAMT:
                return available[key].train(key, pure, site_capacity=site_capacity)
            if key == "RAST_DSL_SPD_aNRTL":
                return available[key].train(key, pure, calibration=binary, site_capacity=vacancy_capacity)
            if key == "RAST_T_Sochard_UNIQUAC":
                return available[key].train(key, pure, calibration=binary, volume_parameters=uniquac_volume,
                                            surface_parameters=uniquac_surface)
            if saturation and key in SATURATION_IDS and tag is not None:
                given = []
                for table, temp in zip(saturation, tag):
                    match = matching_temperature(table, temp)
                    given.append(None if match is None else table[match])
                if any(v is not None for v in given):
                    return available[key].train(key, pure, calibration=binary, saturation_fugacity=tuple(given))
            return available[key].train(key, pure, calibration=binary)
        method, route = ROUTES[key]
        if tag is None:
            fitted = [fit_pure(method, *gas) for gas in pure]
        else:
            if (method, tag) not in unary:
                unary[method, tag] = [fit_pure(method, *gas) for gas in pure]
            fitted = unary[method, tag]
        return lambda f: predict(route, fitted, f)

    def train(key, temps, calibration_t, isobar=None, input_t=None):
        pure = tuple(tuple(np.asarray(v, dtype=float) for v in curve[t]) for curve, t in zip(curves, temps))
        if key == supplied.WILKINS:
            names = (labels["component_1"], labels["component_2"])
            params = model_inputs[key][input_t] if input_t is not None else assess_pure_inputs(pure, names)
            return available[key].train(key, pure, model_inputs=params, calibration=calibration.get(calibration_t))
        if key in supplied.REQUIRED:
            params = model_inputs[key][input_t]
            if key == "Nitta_heterogeneous":
                params = {**params, "temperature_K": input_t}
            return available[key].train(key, pure, model_inputs=params)
        return fit(key, pure, calibration[calibration_t] if calibration_t is not None else None, temps, isobar)

    def train_heat(key, binary):
        return heatfit.train(key, curves, lambda pure, states: fit(key, pure, states), t_ref=reference_temperature,
                             calibration=binary, log=equal_weights)

    for state in states:
        for workflow in workflows:
            scope = registry[workflow]["user_data_status"]
            row = {**state, **labels, "workflow": workflow, "scope": scope, "n_binary_states_supplied": 0}
            if workflow == "RAST_T_Sochard_UNIQUAC" and (uniquac_volume is None or uniquac_surface is None):
                row.update(status="requires_uniquac_parameters",
                           detail="Supply dimensionless UNIQUAC volume (r1, r2) and surface (q1, q2) parameters in gas order.")
                yield row
                continue
            input_t = None
            if workflow in supplied.SUPPORTED:
                input_t = matching_temperature(model_inputs.get(workflow, {}), row["T_K"])
                if input_t is None and workflow in supplied.REQUIRED:
                    row.update(status="requires_model_inputs", detail="Supply --model-inputs for this material, component order and temperature.")
                    yield row
                    continue
            if workflow == "SipsHenry_dry" and wet_components(labels):
                row.update(status="outside_model_domain", detail="The dry Sips–Henry workflow requires a water-free mixture.")
                yield row
                continue
            if workflow in CAMT:
                if site_capacity is None:
                    row.update(status="requires_site_capacity", detail="Supply the shared singly occupied site capacity using --site-capacity (mol/kg).")
                    yield row
                    continue
                row["site_capacity_mol_kg"] = site_capacity
            if workflow == "RAST_DSL_SPD_aNRTL":
                if vacancy_capacity is None:
                    row.update(status="requires_vacancy_capacity", detail="Supply the independently determined empty-surface reference capacity using --vacancy-capacity (mol/kg).")
                    yield row
                    continue
                row["vacancy_capacity_mol_kg"] = vacancy_capacity
            if workflow == "gBET_VLE" and not gbet_tables:
                row.update(status="requires_vle", detail="Supply gBET parameters and a physical dew point at this temperature and gas composition using --gbet-input.")
                yield row
                continue
            if workflow not in ROUTES and workflow not in available and workflow != "gBET_VLE":
                row["status"] = scope
                row["detail"] = "No fresh-data fitting implementation for this workflow."
                yield row
                continue
            temp = row["T_K"]
            by_temperature = has_temperature_term(mode, workflow)
            temps = tuple(matching_temperature(curve, temp) for curve in curves)
            if None in temps and not by_temperature:
                row["status"] = "missing_pure_temperature"
                row["detail"] = "Both pure-component isotherms must be supplied at the requested temperature."
                yield row
                continue
            if workflow in CHEN and area_ratios is None:
                row["status"] = "requires_area_ratios"
                row["detail"] = "Supply --area-ratios R1 R2 (molecular areas relative to vacancy)."
                if scope == "portable_binary_fit" and matching_temperature(calibration, temp) is None:
                    row["detail"] += " This workflow also needs separate binary calibration data at this temperature."
                yield row
                continue
            if workflow in CHEN:
                row["area_ratio_1"], row["area_ratio_2"] = area_ratios
            calibration_t = None
            heat = mode == "heat" and by_temperature
            if scope == "portable_binary_fit" and heat:
                # The heat fit uses the calibration states of all temperatures at the scaled fugacities.
                if not calibration:
                    row["status"] = "missing_binary_calibration"
                    row["detail"] = "Supply separate binary calibration data."
                    yield row
                    continue
                row["n_binary_states_supplied"] = sum(len(group[0]) for group in calibration.values())
            elif scope == "portable_binary_fit":
                calibration_t = matching_temperature(calibration, temp)
                if calibration_t is None:
                    row["status"] = "missing_binary_calibration"
                    row["detail"] = "Supply separate binary calibration data for this temperature."
                    yield row
                    continue
                row["n_binary_states_supplied"] = len(calibration[calibration_t][0])
            if workflow == supplied.WILKINS:
                row["wilkins_pure_basis"] = "user_assessed" if input_t is not None else "AICc"
                calibration_t = matching_temperature(calibration, temp)
                if calibration_t is not None:
                    row["n_binary_states_supplied"] = len(calibration[calibration_t][0])
            isobar = row["P_bar_abs"] if workflow == "RAST_DSL_SPD" else None
            if isobar is not None and calibration_t is not None:
                pressures = calibration[calibration_t][0].sum(axis=1)
                row["n_binary_states_supplied"] = int(np.count_nonzero(np.isclose(pressures, isobar, rtol=1e-8, atol=0)))
            if heat:
                fit_key = (workflow, "heat")
            elif by_temperature:
                fit_key = (workflow, "temperature")
            else:
                fit_key = (workflow, temps, calibration_t, isobar, input_t)
            if workflow != "gBET_VLE" and fit_key not in trained:
                try:
                    if heat:
                        trained[fit_key] = train_heat(workflow, calibration if scope == "portable_binary_fit" else None)
                    elif by_temperature:
                        trained[fit_key] = temperature.train(workflow, curves)
                    else:
                        trained[fit_key] = train(workflow, temps, calibration_t, isobar, input_t)
                except SelectionPending as exc:
                    trained[fit_key] = exc
                except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                    trained[fit_key] = str(exc) or "Fit failed"
            fitted = trained.get(fit_key)
            if isinstance(fitted, SelectionPending):
                row.update(describe_candidates(fitted, row["P_bar_abs"], row["y1"]))
                yield row
                continue
            if isinstance(fitted, str):
                row.update(status="fit_failed", detail=fitted)
                yield row
                continue
            if by_temperature:
                if heat:
                    row["detail"] = (f"heat fit: T_ref {fitted.t_ref:g} K, dH {fitted.delta_h[0]:.2f} and "
                                     f"{fitted.delta_h[1]:.2f} kJ/mol")
                else:
                    row["detail"] = "temperature fit"
                if None in temps:
                    row["detail"] += "; no pure-component data at this temperature"
                fitted = fitted.at(temp)
            if workflow == supplied.WILKINS:
                row.update(wilkins_pure_models="/".join(fitted.pure_models), wilkins_pairing=fitted.pairing,
                           wilkins_selection_basis=fitted.selection_basis)
            p, y = row["P_bar_abs"], row["y1"]
            try:
                fugacities = np.asarray([p*y, p*(1-y)])
                if workflow == "RAST_DSL_SPD":
                    x1, x2, outside = fitted.composition(fugacities)
                    if not (0 <= x1 <= 1 and 0 <= x2 <= 1 and math.isclose(x1+x2, 1, abs_tol=1e-9)):
                        raise ValueError("Invalid adsorbed-phase composition")
                    row.update(status="composition_only", x1_pred=x1, x2_pred=x2,
                               outside_pure_range=str(bool(outside)).lower(),
                               detail="Talu SPD predicts adsorbed mole fractions at the calibrated pressure.")
                    yield row
                    continue
                if workflow == "gBET_VLE":
                    from .multilayer.gbet import predict as gbet_predict, GBETDomainError
                    matched = matching_temperature(gbet_tables, temp)
                    node = None
                    if matched is not None:
                        parameters, dew = gbet_tables[matched]
                        node = next((value for gas_y, value in dew.items() if abs(gas_y-y) <= Y_TOL), None)
                    if node is None:
                        row.update(status="requires_vle", detail="No supplied dew-point data at this temperature and gas composition.")
                        yield row
                        continue
                    try:
                        q1, q2 = gbet_predict(parameters, fugacities, node["dew_pressure_bar"], node["liquid_mole_fractions"], node["eta"])
                    except GBETDomainError as exc:
                        row.update(status="outside_model_domain", detail=str(exc))
                        yield row
                        continue
                    outside = any(f>0 and not min(curve[t][0])<=f<=max(curve[t][0]) for f,curve,t in zip(fugacities,curves,temps))
                else:
                    q1, q2, outside = fitted(fugacities)
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row.update(status="prediction_failed", detail=str(exc))
                yield row
                continue
            if (math.isfinite(q1) and q1 < 0) or (math.isfinite(q2) and q2 < 0):
                row.update(status="prediction_failed", detail="Model returned a negative absolute uptake.")
                yield row
                continue
            row["outside_pure_range"] = str(bool(outside)).lower()
            if not (math.isfinite(q1) and math.isfinite(q2)):
                row["status"] = "outside_pure_range" if outside else "prediction_failed"
                row["detail"] = "No finite mixture uptake available."
                yield row
                continue
            row["status"] = "extrapolated" if outside else "ok"
            if q1 + q2 > 0:
                row.update(x1_pred=q1/(q1+q2), x2_pred=q2/(q1+q2))
            for key, val in zip(QUANTITIES, (q1, q2, q1+q2)):
                row[f"{key}_pred_mol_kg"] = val
                if REFERENCE[key] in row:
                    ref = row[REFERENCE[key]]
                    diff = val-ref
                    row[f"{key}_error_mol_kg"] = diff
                    row[f"{key}_abs_error_mol_kg"] = abs(diff)
                    if ref > 0:
                        row[f"{key}_abs_pct_error"] = 100*abs(diff)/ref
            yield row


SUMMARY_FIELDS = ["workflow", "quantity", "n_states", "n_predicted", "n_extrapolated", "n_reference",
                  "n_mae", "mae_mol_kg", "n_mape", "mape_pct"]


def update_scores(scores, row):
    for key in QUANTITIES:
        score = scores[row["workflow"], key]
        score["n_states"] += 1
        score["n_predicted"] += f"{key}_pred_mol_kg" in row
        score["n_extrapolated"] += row["status"] == "extrapolated"
        score["n_reference"] += REFERENCE[key] in row
        if row["status"] == "ok" and REFERENCE[key] in row:
            score["n_mae"] += 1
            score["mae_mol_kg"] += row[f"{key}_abs_error_mol_kg"]
            if f"{key}_abs_pct_error" in row:
                score["n_mape"] += 1
                score["mape_pct"] += row[f"{key}_abs_pct_error"]


@contextmanager
def output_file(path):
    # Leave an existing result intact if a scientific fit or an interrupted run aborts the table.
    stream = NamedTemporaryFile(mode="w", dir=path.parent, encoding="utf-8", newline="", delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            yield stream
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_rows(stream, fields, rows):
    writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def prediction_rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def read_pure_pair(path_1, path_2):
    """Read both pure-component isotherm files and return (curves, labels) in component order."""
    pure1, label1 = pure_input(path_1)
    pure2, label2 = pure_input(path_2)
    if label1["material"] and label2["material"] and label1["material"] != label2["material"]:
        raise ValueError("The pure-component files specify different materials")
    if label1["component"] and label1["component"] == label2["component"]:
        raise ValueError("The two pure-component files specify the same component")
    labels = {"material": label1["material"] or label2["material"],
              "component_1": label1["component"], "component_2": label2["component"]}
    return (pure1, pure2), labels


def run_predictions(args):
    (pure1, pure2), labels = read_pure_pair(args.pure_1, args.pure_2)
    states = states_input(args.states, labels)
    gbet_path = getattr(args, "gbet_input", None)
    parameters_path = getattr(args, "model_inputs", None)
    decision_path = getattr(args, "wilkins_decision", None)
    saturation_path = getattr(args, "saturation_fugacity", None)
    input_paths = [p.resolve() for p in (args.pure_1, args.pure_2, args.states, args.calibration, gbet_path,
                                         parameters_path, decision_path, saturation_path) if p]
    output_paths = [p.resolve() for p in (args.output, args.summary, args.comparison) if p]
    if set(input_paths).intersection(output_paths) or len(set(output_paths)) != len(output_paths):
        raise ValueError("Output paths must differ from input files and from each other")
    if args.area_ratios is not None and not all(math.isfinite(v) and v > 0 for v in args.area_ratios):
        raise ValueError("--area-ratios requires two positive finite dimensionless ratios")
    site_capacity = getattr(args, "site_capacity", None)
    if site_capacity is not None and (not math.isfinite(site_capacity) or site_capacity <= 0):
        raise ValueError("--site-capacity requires a positive finite capacity in mol/kg")
    vacancy_capacity = getattr(args, "vacancy_capacity", None)
    uniquac_volume = getattr(args, "uniquac_volume", None)
    uniquac_surface = getattr(args, "uniquac_surface", None)
    for pair in (uniquac_volume, uniquac_surface):
        if pair is not None and (len(pair) != 2 or not all(math.isfinite(v) and v > 0 for v in pair)):
            raise ValueError("Supply two finite positive UNIQUAC parameters in component order for each input.")
    if vacancy_capacity is not None and (not math.isfinite(vacancy_capacity) or vacancy_capacity <= 0):
        raise ValueError("--vacancy-capacity requires a positive finite capacity in mol/kg")
    available = providers()
    registry = catalog(available)
    workflows = select_workflows(args.workflow, registry, args.calibration is not None, available)
    model_inputs = supplied.parse(json.loads(parameters_path.read_text(encoding="utf-8-sig")), labels, T_TOL_K) if parameters_path else {}
    if decision_path:
        if supplied.WILKINS in model_inputs:
            raise ValueError("Specify the Wilkins decision once, in --wilkins-decision or --model-inputs.")
        shared = [t for t in pure1 if matching_temperature(pure2, t) is not None]
        if len(shared) != 1:
            raise ValueError("A standalone Wilkins decision requires one shared pure temperature. Use --model-inputs for temperature-specific decisions.")
        decision = json.loads(decision_path.read_text(encoding="utf-8-sig"))
        if isinstance(decision, dict) and "inputs" in decision:
            decision = decision["inputs"]
        envelope = {"material": labels["material"], "components": [labels["component_1"], labels["component_2"]],
                    "conditions": [{"workflow": supplied.WILKINS, "T_K": shared[0], "parameters": decision}]}
        model_inputs.update(supplied.parse(envelope, labels, T_TOL_K))
    if set(model_inputs).difference(workflows):
        raise ValueError("--model-inputs contains a model outside the selected workflows.")
    gbet_tables = read_gbet_conditions(gbet_path, labels)
    if gbet_path and not args.workflow:
        workflows.append("gBET_VLE")
    if gbet_path and "gBET_VLE" not in workflows:
        raise ValueError("--gbet-input requires selecting gBET_VLE.")
    if args.calibration and not any(registry[k]["user_data_status"] in ("portable_binary_fit", "adaptive_selection") for k in workflows):
        raise ValueError("The selected workflows do not use binary calibration; omit --calibration or include a calibrated workflow")
    calibration = read_calibration(args.calibration, labels, states)
    labels["component_1"] = labels["component_1"] or "1"
    labels["component_2"] = labels["component_2"] or "2"
    if labels["component_1"] == labels["component_2"]:
        raise ValueError("The two components must be different")
    saturation = None
    if saturation_path:
        if getattr(args, "temperature_fit", None) == "heat":
            raise ValueError("--saturation-fugacity applies to fits at one temperature; it cannot be combined with --temperature-fit heat")
        if not SATURATION_IDS.intersection(workflows):
            raise ValueError("--saturation-fugacity applies only to the extended BET workflows "
                             f"({', '.join(sorted(SATURATION_IDS))}); none is selected")
        saturation = read_saturation(saturation_path, labels)
    scores = {(wf, key): {**dict.fromkeys(SUMMARY_FIELDS, 0), "workflow": wf, "quantity": key}
              for wf in workflows for key in QUANTITIES}
    rows = evaluate((pure1, pure2), labels, states, workflows, registry, available, calibration,
                    args.area_ratios, site_capacity, vacancy_capacity, gbet_tables, uniquac_volume, uniquac_surface,
                    temperature_fit=getattr(args, "temperature_fit", None),
                    reference_temperature=getattr(args, "reference_temperature", None),
                    equal_weights=getattr(args, "equal_temperature_weights", False), model_inputs=model_inputs,
                    saturation=saturation)
    with output_file(args.output) as out:
        writer = csv.DictWriter(out, fieldnames=PREDICTION_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            if args.summary:
                update_scores(scores, row)
    if args.summary:
        for score in scores.values():
            for qty, count in (("mae_mol_kg", "n_mae"), ("mape_pct", "n_mape")):
                score[qty] = score[qty] / score[count] if score[count] else ""
        with output_file(args.summary) as out:
            write_rows(out, SUMMARY_FIELDS, scores.values())
    if args.comparison:
        from .core.comparison import common_summary

        fields, records = common_summary(lambda: prediction_rows(args.output), workflows)
        with output_file(args.comparison) as out:
            write_rows(out, fields, records)


HEAT_FIELDS = ["method", "workflow", "component", "T_ref_K", "T_K", "theta", "q_mol_kg", "dH_kJ_mol", "rmse", "detail"]


def heat_rows(curves, labels, workflows, registry, available, calibration, area_ratios, *, reference_temperature=None,
              equal_weights=False, virial=None, n_loading=9):
    """Yield the rows of the heat table.

    Clausius-Clapeyron method, for each workflow and gas: one row with dH and the RMSE of theta,
    then one row for each temperature with the fitted theta. Virial method (``virial`` is the
    number of a and b coefficients), for each gas: dH at ``n_loading`` loadings from zero to the
    largest measured loading, with the RMSE of ln f.
    """
    names = (labels["component_1"], labels["component_2"])
    t_ref = heatfit.reference_temperature(curves, reference_temperature)
    cache = {}
    state = {"state_id": "heat", "T_K": t_ref, "P_bar_abs": 1.0, "y1": 0.5}
    for row in evaluate(curves, labels, [state], workflows, registry, available, calibration, area_ratios, cache=cache,
                        temperature_fit="heat", reference_temperature=t_ref, equal_weights=equal_weights):
        workflow = row["workflow"]
        model = cache["trained"].get((workflow, "heat"))
        if not isinstance(model, heatfit.HeatModel):
            yield {"method": "clausius_clapeyron", "workflow": workflow, "T_ref_K": t_ref,
                   "detail": f"{row.get('status', '')}: {row.get('detail', '')}".strip(": ")}
            continue
        for c, name in enumerate(names):
            base = {"method": "clausius_clapeyron", "workflow": workflow, "component": name, "T_ref_K": model.t_ref}
            yield {**base, "dH_kJ_mol": model.delta_h[c], "rmse": model.rmse[c],
                   "detail": "RMSE of theta" + ("" if model.refitted else "; the model is the fit at T_ref only")}
            for temperature_k, factor in model.factors[c]:
                yield {**base, "T_K": temperature_k, "theta": factor}
    if virial:
        n_a, n_b = virial
        for curve, name in zip(curves, names):
            base = {"method": "virial", "workflow": f"a{n_a}_b{n_b}", "component": name}
            try:
                found = heatfit.virial(curve, n_a, n_b)
            except ValueError as exc:
                yield {**base, "detail": str(exc)}
                continue
            top = max(max(q) for _, q in curve.values())
            for loading in np.linspace(0.0, top, n_loading):
                yield {**base, "q_mol_kg": float(loading), "dH_kJ_mol": float(heatfit.virial_heat(found["a"], loading)),
                       "rmse": found["rmse"], "detail": "RMSE of ln f"}


def run_heat(args):
    (pure1, pure2), labels = read_pure_pair(args.pure_1, args.pure_2)
    if args.output.resolve() in [p.resolve() for p in (args.pure_1, args.pure_2, args.calibration) if p]:
        raise ValueError("The output path must differ from the input files")
    if args.area_ratios is not None and not all(math.isfinite(v) and v > 0 for v in args.area_ratios):
        raise ValueError("--area-ratios requires two positive finite dimensionless ratios")
    if args.virial is not None and min(args.virial) < 1:
        raise ValueError("--virial requires one a and one b coefficient or more")
    available = providers()
    registry = catalog(available)
    workflows = select_workflows(args.workflow, registry, args.calibration is not None, available)
    calibration = read_calibration(args.calibration, labels, [])
    labels["component_1"] = labels["component_1"] or "1"
    labels["component_2"] = labels["component_2"] or "2"
    rows = heat_rows((pure1, pure2), labels, workflows, registry, available, calibration, args.area_ratios,
                     reference_temperature=args.reference_temperature, equal_weights=args.equal_temperature_weights,
                     virial=args.virial)
    with output_file(args.output) as out:
        writer = csv.DictWriter(out, fieldnames=HEAT_FIELDS, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="mixisobench", description=__doc__)
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    workflows = sub.add_parser("workflows", help="List workflow IDs, models and fitting requirements")
    workflows.add_argument("--format", choices=("csv", "grouped"), default="csv",
                           help="CSV (default) or text grouped by model family and form")
    workflows.add_argument("--family", choices=FAMILIES, help="Show one family from the historical model diagram")
    wilkins = sub.add_parser("wilkins", help="Follow the Wilkins DSBET submodel and site-pairing guide (SI Figs. S3 and S4)")
    wilkins.add_argument("input", type=Path, help="JSON with the two pure-component fit assessments and any coadsorption evidence")
    command = sub.add_parser("predict", help="Predict binary absolute uptake from pure-component isotherms under the ideal-gas assumption")
    for n in ("pure-1", "pure-2", "states", "output"):
        command.add_argument("--"+n, type=Path, required=True)
    command.add_argument("--area-ratios", nargs=2, metavar=("R1", "R2"), type=float, help="Component 1 and 2 molecular areas divided by vacancy area (dimensionless; Chen generalized Langmuir only)")
    command.add_argument("--temperature-fit", nargs="?", const="sites", choices=("heat", "sites"),
                         help="heat: fit each workflow at a reference temperature and one heat of adsorption for each gas, with the "
                              "steps of AIM HeatFit; each workflow then also predicts at a temperature without pure-component data. "
                              "sites (also without a value): fit the Langmuir and dual-site Langmuir pure-component isotherms at all "
                              "temperatures with b(T) = b0 exp(-dU/(R T)) for each site")
    heat_help = ("Reference temperature in K of the heat fit (default: the lowest temperature that both gases have)",
                 "Fit the heat to ln theta, so that each temperature has the same weight (AIM uses theta)")
    command.add_argument("--reference-temperature", type=float, metavar="T_K", help=heat_help[0])
    command.add_argument("--equal-temperature-weights", action="store_true", help=heat_help[1])
    command.add_argument("--site-capacity", type=float, metavar="MOL_PER_KG", help="Independent molar inventory of shared, singly occupied sites for CAMT")
    command.add_argument("--vacancy-capacity", type=float, metavar="MOL_PER_KG", help="Empty-surface reference capacity for SPD-aNRTL RAST (mol/kg)")
    command.add_argument("--gbet-input", type=Path, help="gBET parameters and composition-specific dew-point data in JSON")
    command.add_argument("--model-inputs", type=Path, help="Material, ordered components and temperature-specific model parameters in JSON")
    command.add_argument("--saturation-fugacity", type=Path, metavar="CSV",
                         help="Known saturation fugacities: a CSV with T_K, component and f_sat_bar (bar). The extended BET "
                              "workflows (BET_*, DBET_*) then hold the multilayer constant of that gas at 1/f_sat, so that its "
                              "BET terms diverge at the saturation fugacity, instead of fitting it. For a vapor well below its "
                              "critical point, f_sat is close to the vapor pressure. A gas or temperature without a row is fitted")
    command.add_argument("--uniquac-volume", nargs=2, type=float, metavar=("R1", "R2"), help="Dimensionless UNIQUAC volume parameters in component order")
    command.add_argument("--uniquac-surface", nargs=2, type=float, metavar=("Q1", "Q2"), help="Dimensionless UNIQUAC surface parameters in component order")
    command.add_argument("--calibration", type=Path, help="Independent binary fitting states with both component loadings; must be disjoint from --states")
    command.add_argument("--summary", type=Path, help="Write MAE and MAPE on individually supported validation rows")
    command.add_argument("--comparison", type=Path, help="Compare supported workflows on the same binary data points")
    command.add_argument("--wilkins-decision", type=Path, help="Wilkins fit and pairing decision JSON for a single temperature; accepts a downloaded decision record or guide inputs.")
    command.add_argument("--workflow", action="append", help="Repeat a workflow ID or number. Use 'all' for the numbered catalogue or 'legacy44' for the original 44. The default selects by input availability. Select IAST_tabulated explicitly for the control.")
    heat = sub.add_parser("heat", help="Heat of adsorption of each gas from pure-component isotherms at two temperatures or more "
                                       "(the Clausius-Clapeyron and virial methods of AIM HeatFit)")
    for n in ("pure-1", "pure-2", "output"):
        heat.add_argument("--"+n, type=Path, required=True)
    heat.add_argument("--workflow", action="append", help="Repeat with the desired workflow IDs. Default: as for predict")
    heat.add_argument("--reference-temperature", type=float, metavar="T_K", help=heat_help[0])
    heat.add_argument("--equal-temperature-weights", action="store_true", help=heat_help[1])
    heat.add_argument("--virial", nargs=2, type=int, metavar=("N_A", "N_B"),
                      help="Also fit the virial equation with N_A and N_B coefficients; it gives the heat against loading")
    heat.add_argument("--calibration", type=Path, help="Binary fitting states for the workflows that need them")
    heat.add_argument("--area-ratios", nargs=2, metavar=("R1", "R2"), type=float,
                      help="Area ratios for the Chen generalized Langmuir workflows")
    app = sub.add_parser("app", help="Write the browser workbench as one HTML file and open it")
    app.add_argument("--output", type=Path, default=Path("mixisobench-workbench.html"),
                     help="HTML file to write (default: mixisobench-workbench.html)")
    app.add_argument("--no-open", action="store_true", help="Write the file without opening a browser")
    app.add_argument("--pyodide-url", help="Base URL of a Pyodide distribution with numpy and scipy "
                                           "(default: the pinned jsDelivr release)")
    args = parser.parse_args(argv)
    try:
        if args.command == "workflows":
            if sys.platform == "win32" and sys.stdout is sys.__stdout__ and not sys.stdout.isatty():
                sys.stdout.reconfigure(encoding="utf-8")
            registry = catalog()
            if args.family:
                registry = {key: row for key, row in registry.items() if row["model_family"] == args.family}
            if args.format == "grouped":
                write_grouped_catalog(sys.stdout, registry)
            else:
                fields = ["workflow", "row", "model_family", "model_form", "fit", "binary_calibration", "area_ratios_required", "user_data_status",
                          "site_capacity_required", "vacancy_capacity_required", "vle_required", "uniquac_structure_required", "model_inputs_required", "observable", "pure_input", "assignment",
                          "nonideality", "heterogeneity", "size_effect",
                          "origin_year", "origin_authors", "origin_role", "origin_url", "provenance", "source_urls"]
                write_rows(sys.stdout, fields, registry.values())
        elif args.command == "wilkins":
            from .multilayer.wilkins import select_dsbet

            inputs = json.loads(args.input.read_text(encoding="utf-8-sig"))
            if isinstance(inputs, dict) and "inputs" in inputs:
                inputs = inputs["inputs"]
            if not isinstance(inputs, dict) or "components" not in inputs:
                raise ValueError("The guide input must be a JSON object with a 'components' list.")
            try:
                decision = select_dsbet(**inputs)
            except TypeError as exc:
                raise ValueError(f"Invalid Wilkins guide input: {exc}") from exc
            print(json.dumps(decision, indent=2))
        elif args.command == "app":
            from .workbench import write_workbench

            path = write_workbench(args.output, pyodide_url=args.pyodide_url)
            print(f"Wrote {path}", file=sys.stderr)
            if not args.no_open:
                import webbrowser

                webbrowser.open(path.resolve().as_uri())
        elif args.command == "heat":
            run_heat(args)
        else:
            run_predictions(args)
    except (ValueError, OSError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
