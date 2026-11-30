"""Fit binary adsorption models to two pure isotherms and evaluate supplied states."""

import argparse
from bisect import bisect_left, bisect_right
import csv
import io
from contextlib import contextmanager
import math
import sys
from tempfile import NamedTemporaryFile
from importlib import import_module
from importlib.resources import files
from pathlib import Path

import numpy as np

from . import __version__, aif, heatfit, temperature
from .models import fit_pure, predict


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
CHEN = {"Chen_gL_predictive", "Chen_gL"}
PROVIDER_MODULES = ("vacancy", "cohort", "activity")
# Absolute tolerances for temperatures shared across input files and for detecting overlapping observations.
T_TOL_K = 1e-5
P_TOL_BAR = 1e-6
Y_TOL = 1e-7
QUANTITIES = ("q1", "q2", "q_total")
REFERENCE = {q: f"{q}_ref_mol_kg" for q in QUANTITIES}
STATE_FIELDS = ["state_id", "design_id", "step", "cell", "T_K", "P_bar_abs", "y1"]
PREDICTION_FIELDS = [
    *STATE_FIELDS, "material", "component_1", "component_2", "workflow", "scope",
    "status", "detail", "n_binary_states_supplied", "area_ratio_1", "area_ratio_2", "outside_pure_range",
    *(f"{q}_pred_mol_kg" for q in QUANTITIES),
    *REFERENCE.values(), "total_reference_source",
    *(f"{q}_{metric}" for q in QUANTITIES for metric in ("error_mol_kg", "abs_error_mol_kg", "abs_pct_error")),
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
    with files("mixture_isotherms").joinpath("data/workflows.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        key = row["workflow"]
        row["area_ratios_required"] = str(key in CHEN).lower()
        if key in ROUTES or key in available:
            row["user_data_status"] = (
                "portable_binary_fit" if row["binary_calibration"].lower() == "true" else "portable_model_form"
            )
        elif row["binary_calibration"].lower() == "true":
            row["user_data_status"] = "binary_calibration_not_implemented"
        else:
            row["user_data_status"] = "paper_replay_only"
    rows.append({
        "workflow": CONTROL, "row": "", "model_family": "Adsorbed solution theories",
        "model_form": "Ideal adsorbed solution theory (IAST)", "fit": "Tabulated pure inputs",
        "binary_calibration": "false", "area_ratios_required": "false", "user_data_status": "additional_control",
    })
    return {r["workflow"]: r for r in rows}


def write_grouped_catalog(stream, registry):
    families = {}
    for key, row in registry.items():
        if key != CONTROL:
            forms = families.setdefault(row["model_family"], {})
            forms.setdefault(row["model_form"], []).append(row)
    form_count = sum(len(forms) for forms in families.values())
    print(f"{form_count} model forms, {len(registry) - 1} benchmark workflows", file=stream)
    print("All workflows use two pure isotherms at the same temperature.", file=stream)
    print("[binary] also needs mixture loadings for calibration.", file=stream)
    print("[areas] also needs molecular areas relative to the vacancy area.", file=stream)
    for family, forms in families.items():
        print(f"\n{family}", file=stream)
        for form, rows in forms.items():
            print(f"  {form}", file=stream)
            for row in rows:
                label = row["fit"]
                if row["binary_calibration"] == "true":
                    label += "  [binary]"
                if row["area_ratios_required"] == "true":
                    label += "  [areas]"
                print(f"    {row['workflow']}  |  {label}", file=stream)
    control = registry[CONTROL]
    print("\nAdditional control (outside the benchmark count)", file=stream)
    print(f"    {control['workflow']}  |  {control['fit']}", file=stream)


def read_table(path, required):
    text = path.read_text(encoding="utf-8-sig")
    if aif.is_aif(text):
        # An Adsorption Information File: one pure isotherm, or the states of a binary mixture.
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
            raise ValueError(f"{path}: use one {field} per pure isotherm file")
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


def select_workflows(requested, registry, has_calibration=False):
    if not requested:
        allowed = {"portable_model_form", "additional_control"}
        if has_calibration:
            allowed.add("portable_binary_fit")
        return [k for k, r in registry.items() if r["user_data_status"] in allowed]
    if requested == ["all"]:
        return [k for k in registry if k != CONTROL]
    unknown = [v for v in requested if v not in registry]
    if unknown:
        raise ValueError(f"Unknown workflow(s) {', '.join(unknown)}. Use 'mixisobench workflows' to list IDs; use 'all' by itself.")
    return list(dict.fromkeys(requested))


def fit_mode(value):
    """The pure-fit mode: None (each temperature), "heat" or "sites". True is "sites"."""
    if value in (None, False, "", "each"):
        return None
    if value is True:
        return "sites"
    if value in ("heat", "sites"):
        return value
    raise ValueError(f"Unknown temperature fit {value!r}; use heat or sites")


def evaluate(curves, labels, states, workflows, registry, available, calibration, area_ratios, cache=None,
             temperature_fit=False, reference_temperature=None, equal_weights=False):
    """Yield one prediction row per state and workflow.

    Pass the same dict as cache in later calls to reuse the fitted models. It is
    valid only for the same pure data, calibration data, area ratios and fit options.

    temperature_fit is False, "heat" or "sites" (True is "sites").

    "heat": each workflow is fitted at reference_temperature (default: the lowest temperature
    that both gases have). One heat for each gas then scales the fugacity at the other
    temperatures, with the steps of AIM HeatFit (see heatfit). With equal_weights the heat comes
    from ln theta and not from theta. Each workflow then gives a prediction at each temperature,
    also at a temperature without pure data.

    "sites": the workflows in temperature.IDS fit their pure isotherms at all temperatures with
    b(T) = b0 exp(-dU/(R T)) for each site. The other workflows do not change.
    """
    if cache is None:
        cache = {}
    mode = fit_mode(temperature_fit)
    unary = cache.setdefault("unary", {})
    trained = cache.setdefault("trained", {})

    def fit(key, pure, binary, tag=None):
        if key not in ROUTES:
            if key in CHEN:
                return available[key].train(key, pure, calibration=binary, area_ratios=area_ratios)
            return available[key].train(key, pure, calibration=binary)
        method, route = ROUTES[key]
        if tag is None:
            fitted = [fit_pure(method, *gas) for gas in pure]
        else:
            if (method, tag) not in unary:
                unary[method, tag] = [fit_pure(method, *gas) for gas in pure]
            fitted = unary[method, tag]
        return lambda f: predict(route, fitted, f)

    def train(key, temps, calibration_t):
        pure = tuple(tuple(np.asarray(v, dtype=float) for v in curve[t]) for curve, t in zip(curves, temps))
        return fit(key, pure, calibration[calibration_t] if calibration_t is not None else None, temps)

    def train_heat(key, binary):
        return heatfit.train(key, curves, lambda pure, states: fit(key, pure, states), t_ref=reference_temperature,
                             calibration=binary, log=equal_weights)

    for state in states:
        for workflow in workflows:
            scope = registry[workflow]["user_data_status"]
            row = {**state, **labels, "workflow": workflow, "scope": scope, "n_binary_states_supplied": 0}
            if workflow not in ROUTES and workflow not in available:
                row["status"] = scope
                row["detail"] = "No fresh-data fitting implementation for this workflow."
                yield row
                continue
            temp = row["T_K"]
            by_temperature = mode == "heat" or (mode == "sites" and workflow in temperature.IDS)
            temps = tuple(matching_temperature(curve, temp) for curve in curves)
            if None in temps and not by_temperature:
                row["status"] = "missing_pure_temperature"
                row["detail"] = "Both pure isotherms must be supplied at the requested temperature."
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
            if scope == "portable_binary_fit" and mode == "heat":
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
            if mode == "heat":
                fit_key = (workflow, "heat")
            else:
                fit_key = (workflow, "temperature") if by_temperature else (workflow, temps, calibration_t)
            if fit_key not in trained:
                try:
                    if mode == "heat":
                        trained[fit_key] = train_heat(workflow, calibration if scope == "portable_binary_fit" else None)
                    elif by_temperature:
                        trained[fit_key] = temperature.train(workflow, curves)
                    else:
                        trained[fit_key] = train(workflow, temps, calibration_t)
                except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                    trained[fit_key] = str(exc) or "Fit failed"
            fitted = trained[fit_key]
            if isinstance(fitted, str):
                row.update(status="fit_failed", detail=fitted)
                yield row
                continue
            if by_temperature:
                if mode == "heat":
                    row["detail"] = (f"heat fit: T_ref {fitted.t_ref:g} K, dH {fitted.delta_h[0]:.2f} and "
                                     f"{fitted.delta_h[1]:.2f} kJ/mol")
                else:
                    row["detail"] = "temperature fit"
                if None in temps:
                    row["detail"] += "; no pure data at this temperature"
                fitted = fitted.at(temp)
            p, y = row["P_bar_abs"], row["y1"]
            try:
                q1, q2, outside = fitted(np.asarray([p*y, p*(1-y)]))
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
    """Read both pure-isotherm files and return (curves, labels) in component order."""
    pure1, label1 = pure_input(path_1)
    pure2, label2 = pure_input(path_2)
    if label1["material"] and label2["material"] and label1["material"] != label2["material"]:
        raise ValueError("The pure files specify different materials")
    if label1["component"] and label1["component"] == label2["component"]:
        raise ValueError("The two pure files specify the same component")
    labels = {"material": label1["material"] or label2["material"],
              "component_1": label1["component"], "component_2": label2["component"]}
    return (pure1, pure2), labels


def run_predictions(args):
    (pure1, pure2), labels = read_pure_pair(args.pure_1, args.pure_2)
    states = states_input(args.states, labels)
    input_paths = [p.resolve() for p in (args.pure_1, args.pure_2, args.states, args.calibration) if p]
    output_paths = [p.resolve() for p in (args.output, args.summary, args.comparison) if p]
    if set(input_paths).intersection(output_paths) or len(set(output_paths)) != len(output_paths):
        raise ValueError("Output paths must differ from input files and from each other")
    if args.area_ratios is not None and not all(math.isfinite(v) and v > 0 for v in args.area_ratios):
        raise ValueError("--area-ratios requires two positive finite dimensionless ratios")
    available = providers()
    registry = catalog(available)
    workflows = select_workflows(args.workflow, registry, args.calibration is not None)
    if args.calibration and not any(registry[k]["user_data_status"] == "portable_binary_fit" for k in workflows):
        raise ValueError("The selected workflows do not use binary calibration; omit --calibration or include a calibrated workflow")
    calibration = read_calibration(args.calibration, labels, states)
    labels["component_1"] = labels["component_1"] or "1"
    labels["component_2"] = labels["component_2"] or "2"
    if labels["component_1"] == labels["component_2"]:
        raise ValueError("The two components must be different")
    scores = {(wf, key): {**dict.fromkeys(SUMMARY_FIELDS, 0), "workflow": wf, "quantity": key}
              for wf in workflows for key in QUANTITIES}
    rows = evaluate((pure1, pure2), labels, states, workflows, registry, available, calibration, args.area_ratios,
                    temperature_fit=args.temperature_fit, reference_temperature=args.reference_temperature,
                    equal_weights=args.equal_temperature_weights)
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
        from .comparison import common_summary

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
    for row in evaluate(curves, labels, [state], workflows, registry, available, calibration, area_ratios, cache,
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
    workflows = select_workflows(args.workflow, registry, args.calibration is not None)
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
    workflows = sub.add_parser("workflows", help="List workflow IDs, model forms and fitting requirements")
    workflows.add_argument("--format", choices=("csv", "grouped"), default="csv",
                           help="CSV (default) or text grouped by model family and form")
    command = sub.add_parser("predict", help="Predict binary absolute uptake from pure isotherms under the ideal-gas assumption")
    for n in ("pure-1", "pure-2", "states", "output"):
        command.add_argument("--"+n, type=Path, required=True)
    command.add_argument("--area-ratios", nargs=2, metavar=("R1", "R2"), type=float, help="Component 1 and 2 molecular areas divided by vacancy area (dimensionless; Chen generalized Langmuir only)")
    command.add_argument("--temperature-fit", nargs="?", const="sites", choices=("heat", "sites"),
                         help="heat: fit each workflow at a reference temperature and one heat for each gas, with the "
                              "steps of AIM HeatFit; each workflow then also predicts at a temperature without pure data. "
                              "sites (also without a value): fit the Langmuir and dual-site Langmuir pure isotherms at all "
                              "temperatures with b(T) = b0 exp(-dU/(R T)) for each site")
    heat_help = ("Reference temperature in K of the heat fit (default: the lowest temperature that both gases have)",
                 "Fit the heat to ln theta, so that each temperature has the same weight (AIM uses theta)")
    command.add_argument("--reference-temperature", type=float, metavar="T_K", help=heat_help[0])
    command.add_argument("--equal-temperature-weights", action="store_true", help=heat_help[1])
    command.add_argument("--calibration", type=Path, help="Independent binary fitting states with both component loadings; must be disjoint from --states")
    command.add_argument("--summary", type=Path, help="Write MAE and MAPE on individually supported validation rows")
    command.add_argument("--comparison", type=Path, help="Compare supported workflows on the same held-out conditions")
    command.add_argument("--workflow", action="append", help="Repeat with the desired workflow IDs, or use all for the 44 manuscript entries. Default: available pure-data forms and tabulated IAST; with --calibration, include available binary fits.")
    heat = sub.add_parser("heat", help="Heat of adsorption of each gas from pure isotherms at two temperatures or more "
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
            registry = catalog()
            if args.format == "grouped":
                write_grouped_catalog(sys.stdout, registry)
            else:
                fields = ["workflow", "row", "model_family", "model_form", "fit", "binary_calibration", "area_ratios_required", "user_data_status"]
                write_rows(sys.stdout, fields, registry.values())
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
