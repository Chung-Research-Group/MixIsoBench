"""In-memory driver for the browser workbench.

CSV text in, plain Python objects out. The same code runs under CPython and
under Pyodide, where the workbench calls it from a web worker or, if the
viewer has no worker thread, from the page in time slices. Fitting and
prediction are those of the command line interface: the driver reads the
tables with the CLI readers and evaluates them with ``cli.evaluate``.

Units follow the CLI: fugacity and pressure in bar, absolute loading in mol/kg.
"""

import csv
import dataclasses
import functools
import io
import json
import math
import tempfile
import time
import traceback
import types
import warnings
from pathlib import Path

import numpy as np

from . import __version__, cli
from .core import aif, composer, heatfit, model_inputs as supplied, models, temperature as temperature_fits
from .core.comparison import common_summary
from .core.registry import FAMILIES
from .multilayer.wilkins import select_dsbet


# Status codes of a grid point of a surface.
OK, EXTRAPOLATED, NO_PREDICTION, FAILED, SELECTION_PENDING = 0, 1, 2, 3, 4
_WILKINS_RECORDED = ("wilkins_pure_models", "wilkins_pure_basis", "wilkins_pairing", "wilkins_selection_basis")
_WILKINS_BOUNDS = ("wilkins_q1_min_mol_kg", "wilkins_q1_max_mol_kg", "wilkins_q2_min_mol_kg", "wilkins_q2_max_mol_kg")
# Half step in ln(f) of the central differences for the Jacobian matrix. An eigenvalue counts as
# negative below -_EIGEN_TOL times the largest matrix element, which is above the difference error.
_STEP = 1e-3
_EIGEN_TOL = 1e-4
# The Gibbs adsorption equation makes the Jacobian matrix dq_i/dln f_j symmetric. A workflow fails the symmetry test
# at a grid point if |J_12 - J_21| is more than this fraction of the largest |J_ij|. With the central differences of
# _STEP, the symmetric workflows of the CALF-20 example give less than 1e-7.
_SYMMETRY_TOL = 1e-3
# Least time in seconds between two progress messages of the predictions.
_PROGRESS_S = 0.25
# The model of IAST, and the IAST workflow that the IAST summary shows first: the first of these that the
# analysis has, with a value at one grid point or more. Experimental papers mostly use IAST with dual-site
# Langmuir fits.
_IAST_FORM = "Ideal adsorbed solution theory (IAST)"
_IAST_FIRST = ("IAST_DSL", "IAST_L", "IAST_S", "IAST_T", "IAST_tabulated")


# Errors of the input or of a numerical method. The bridge gives their message to the page.
_ERRORS = (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError, KeyError)

# Registry flags of inputs that the browser driver does not take, with their names.
_OTHER_INPUTS = (("vacancy_capacity_required", "a vacancy capacity"),
                 ("vle_required", "dew-point data"), ("uniquac_structure_required", "UNIQUAC parameters"))


def _plain(value):
    """Convert arrays and non-finite numbers to JSON-safe lists and None."""
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return _plain(value.tolist())
    if isinstance(value, (np.floating, float)):
        value = float(value)
        return value if math.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _selectivity(q, y1):
    """Selectivity (q1/q2)/(y1/y2) of the loadings q (gas on the first axis) at the gas mole fractions y1.

    y1 matches the last axis of q. The value is NaN where y1 is 0 or 1 or a loading is not positive.
    """
    q = np.asarray(q, dtype=float)
    y = np.asarray(y1, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        s = (q[0] / q[1]) / (y / (1 - y))
    good = np.isfinite(s) & (q[0] > 0) & (q[1] > 0) & (y > 0) & (y < 1)
    return np.where(good, s, np.nan)


def _weighted_band(values, w, log=False):
    """The weighted 16th and 84th percentiles over the first axis of values (one row for each workflow).

    The percentile of a sorted value is its cumulative weight less one half of its own weight. With ``log`` the
    percentiles are found in the logarithm of the positive values.
    """
    low = np.full(values.shape[1:], np.nan)
    high = np.full(values.shape[1:], np.nan)
    for index in np.ndindex(values.shape[1:]):
        v = values[(slice(None),) + index]
        keep = np.isfinite(v) & (w > 0)
        if log:
            keep &= v > 0
        if keep.any():
            x = np.log(v[keep]) if log else v[keep]
            order = np.argsort(x)
            x, ww = x[order], w[keep][order]
            position = (np.cumsum(ww) - 0.5 * ww) / ww.sum()
            low[index], high[index] = np.interp([0.16, 0.84], position, x)
    if log:
        low, high = np.exp(low), np.exp(high)
    return low, high


def _parameters(obj, depth=0, seen=frozenset()):
    """The values that a trained workflow keeps, as plain JSON: numbers, lists, names and nested records.

    Functions give the values of their closure, records their fields. A numeric array of more than 200 values
    (a table of data) gives its size only.
    """
    if isinstance(obj, models.FittedPure):
        return {"equation": obj.method, "parameters": [float(v) for v in obj.parameters],
                "fugacity_range_bar": [obj.f_min, obj.f_max]}
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (int, float, np.integer, np.floating)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist() if obj.size <= 200 else f"array of {obj.size} values"
    if depth > 8 or id(obj) in seen:
        return None
    seen = seen | {id(obj)}
    if isinstance(obj, (list, tuple)):
        if len(obj) > 200 and all(isinstance(v, (int, float)) for v in obj):
            return f"list of {len(obj)} values"
        return [_parameters(v, depth + 1, seen) for v in obj]
    if isinstance(obj, dict):
        return {str(k): _parameters(v, depth + 1, seen) for k, v in obj.items()}
    if isinstance(obj, functools.partial):
        return {"arguments": _parameters(list(obj.args), depth + 1, seen),
                **{str(k): _parameters(v, depth + 1, seen) for k, v in obj.keywords.items()}}
    if isinstance(obj, types.MethodType):
        return _parameters(obj.__self__, depth + 1, seen)
    if isinstance(obj, types.FunctionType):
        out = {name: _parameters(cell.cell_contents, depth + 1, seen)
               for name, cell in zip(obj.__code__.co_freevars, obj.__closure__ or ())}
        return {k: v for k, v in out.items() if v not in (None, {}, [])} or None
    if dataclasses.is_dataclass(obj):
        return {"type": type(obj).__name__,
                **{f.name: _parameters(getattr(obj, f.name), depth + 1, seen) for f in dataclasses.fields(obj)}}
    if hasattr(obj, "__dict__"):
        return {"type": type(obj).__name__,
                **{k: _parameters(v, depth + 1, seen) for k, v in vars(obj).items() if not k.startswith("_")}}
    return None


def _csv_text(fields, rows):
    stream = io.StringIO()
    cli.write_rows(stream, fields, rows)
    return stream.getvalue()


def _number(row, key):
    value = row.get(key)
    return float(value) if value not in (None, "") else math.nan


def _message(exc):
    """One line for an error. An input error gives its message. Another error is a defect: the line names its
    type and the place in the package where it was raised."""
    if isinstance(exc, _ERRORS) and not isinstance(exc, KeyError):
        return str(exc) or type(exc).__name__
    place = ""
    for frame, line in traceback.walk_tb(exc.__traceback__):
        if "mixture_isotherms" in frame.f_code.co_filename:
            place = f" ({Path(frame.f_code.co_filename).name} line {line})"
    return f"{type(exc).__name__}: {exc}{place}"


def _in_fit(exc):
    """Did the error leave ``cli.evaluate`` from its fit step? The fit functions there have names that start
    with "train"; a prediction calls the fitted model."""
    codes = [frame.f_code for frame, _ in traceback.walk_tb(exc.__traceback__)]
    for outer, inner in zip(codes, codes[1:]):
        if outer is cli.evaluate.__code__:
            return inner.co_name.startswith("train")
    return False


def _drain(steps):
    """Run a step generator to its end and return its result."""
    try:
        while True:
            next(steps)
    except StopIteration as stop:
        return stop.value


class Session:
    """Two pure-component isotherms, optional binary data and calibration, and the fits made from them."""

    def __init__(self, pure_1, pure_2, *, states=None, calibration=None, area_ratios=None, temperature_fit=False,
                 reference_temperature=None, equal_weights=False, site_capacity=None, model_inputs=None,
                 saturation=None):
        # temperature_fit is False, "heat" or "sites" (True is "sites"); see cli.evaluate.
        # "heat": each workflow is fitted at the reference temperature, and one heat for each gas scales the
        # fugacity at the other temperatures (the steps of AIM HeatFit). "sites": the Langmuir and dual-site
        # Langmuir workflows fit all temperatures with b(T) = b0 exp(-dU/(R T)) for each site.
        # With one of the two, a workflow with a temperature term also predicts at a temperature without pure-component data.
        # saturation: CSV text with T_K, component and f_sat_bar, as for --saturation-fugacity. The extended BET
        # workflows then hold the multilayer constant of a gas at 1/f_sat at that temperature (see cli.read_saturation).
        self.temperature_fit = cli.fit_mode(temperature_fit) or False
        self.equal_weights = bool(equal_weights)
        # A table is CSV text or AIF text. A pure-component table can also be a list of texts, one for each temperature.
        # ``converted`` keeps the CSV text of each table that was not CSV; ``notes`` says what the reader changed.
        self.converted, self.notes = {}, {}
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)

            def table(name, text):
                path = folder / name
                path.write_text(text, encoding="utf-8", newline="")
                return path

            def pure(name, value):
                if isinstance(value, str) and not aif.is_aif(value):
                    return table(name + ".csv", value)
                self.converted[name], self.notes[name] = aif.pure_table(value)
                return table(name + ".csv", self.converted[name])

            def mixture(name, value, labels):
                if not (value and value.strip()):
                    return None
                if aif.is_aif(value):
                    value, self.notes[name] = aif.states_table(value, (labels["component_1"], labels["component_2"]))
                    self.converted[name] = value
                return table(name + ".csv", value)

            try:
                curves, labels = cli.read_pure_pair(pure("pure_1", pure_1), pure("pure_2", pure_2))
                path = mixture("states", states, labels)
                rows = cli.states_input(path, labels) if path else []
                binary = cli.read_calibration(mixture("calibration", calibration, labels), labels, rows)
            except (ValueError, OSError) as exc:
                # Name the table without the temporary folder.
                raise ValueError(str(exc).replace(str(folder) + "/", "").replace(str(folder) + "\\", "")) from None
        self.model_inputs = supplied.parse(model_inputs, labels, cli.T_TOL_K) if model_inputs is not None else {}
        self.site_capacity = None if site_capacity is None else float(site_capacity)
        if self.site_capacity is not None and (not math.isfinite(self.site_capacity) or self.site_capacity <= 0):
            raise ValueError("Shared site capacity must be positive and finite (mol/kg).")
        labels["component_1"] = labels["component_1"] or "1"
        labels["component_2"] = labels["component_2"] or "2"
        if labels["component_1"] == labels["component_2"]:
            raise ValueError("The two components must be different")
        if area_ratios is not None:
            area_ratios = tuple(float(v) for v in area_ratios)
            if len(area_ratios) != 2 or not all(math.isfinite(v) and v > 0 for v in area_ratios):
                raise ValueError("Area ratios must be two positive finite dimensionless numbers")
        self.curves, self.labels, self.states = curves, labels, rows
        self.calibration, self.area_ratios = binary, area_ratios
        self.reference_temperature = None
        self.saturation = None
        if saturation and saturation.strip():
            if self.temperature_fit == "heat":
                raise ValueError("Saturation fugacity: it applies to fits at one temperature; turn off the heat fit "
                                 "or remove the saturation fugacities")
            with tempfile.TemporaryDirectory() as folder:
                path = Path(folder) / "saturation.csv"
                path.write_text(saturation, encoding="utf-8", newline="")
                try:
                    table = cli.read_saturation(path, labels)
                except ValueError as exc:
                    raise ValueError("Saturation fugacity: " + str(exc).replace(str(path), "table")) from None
            if any(table):
                self.saturation = table
        if self.temperature_fit == "heat":
            self.reference_temperature = heatfit.reference_temperature(
                curves, None if reference_temperature in (None, "") else float(reference_temperature))
        self.available = cli.providers()
        self.registry = cli.catalog(self.available)
        self._cache = {}
        self._analyses = {}      # temperature (K) -> analysis
        self._analysis = None    # the analysis at the first temperature of the last run

    # ------------------------------------------------------------------ inputs

    def temperatures(self):
        """Temperatures (K) at which both pure-component isotherms are supplied."""
        return sorted(t for t in self.curves[0] if cli.matching_temperature(self.curves[1], t) is not None)

    def pure_data(self, temperature):
        """Positive-fugacity pure-component data of both gases at one temperature, sorted by fugacity."""
        data = []
        for curve in self.curves:
            t = cli.matching_temperature(curve, temperature)
            if t is None:
                raise ValueError(f"Both pure-component isotherms must be supplied at {temperature} K")
            f, q = (np.asarray(v, dtype=float) for v in curve[t])
            keep = f > 0
            order = np.argsort(f[keep], kind="stable")
            data.append((f[keep][order], q[keep][order]))
        return data

    def info(self):
        references = {q: sum(cli.REFERENCE[q] in s for s in self.states) for q in cli.QUANTITIES}
        temps = self.temperatures()
        pure = []
        for t in temps:
            pure.append([{"f": f, "q": q} for f, q in self.pure_data(t)])
        # Each loaded isotherm, also at a temperature that only one file has, for the charts of the input.
        isotherms = []
        for c, curve in enumerate(self.curves):
            listed = []
            for t in sorted(curve):
                f, q = (np.asarray(v, dtype=float) for v in curve[t])
                keep = f > 0
                order = np.argsort(f[keep], kind="stable")
                listed.append({"T": t, "f": f[keep][order], "q": q[keep][order],
                               "shared": cli.matching_temperature(self.curves[1 - c], t) is not None})
            isotherms.append(listed)
        return _plain({
            "version": __version__, "labels": self.labels, "temperatures": temps, "pure": pure,
            "isotherms": isotherms, "notes": self.notes, "temperature_fit": self.temperature_fit,
            "reference_temperature": self.reference_temperature,
            "n_states": len(self.states),
            "state_temperatures": sorted({s["T_K"] for s in self.states}),
            "state_pressures": sorted({s["P_bar_abs"] for s in self.states}),
            "state_compositions": sorted({s["y1"] for s in self.states if 0 < s["y1"] < 1}),
            "references": references,
            "calibration": {str(t): len(pairs[0]) for t, pairs in self.calibration.items()},
            "area_ratios": self.area_ratios,
            "saturation": [{str(t): f for t, f in sorted(table.items())} for table in self.saturation] if self.saturation else None,
            "saturation_workflows": sorted(cli.SATURATION_IDS),
            "wilkins_conditions": self.model_inputs.get("Wilkins_selected", {}),
            "default_workflows": cli.select_workflows(None, self.registry, bool(self.calibration)),
        })

    def catalog(self):
        """The workflow registry in order, with what each entry needs from this session."""
        rows = [self._catalog_row(key, row) for key, row in self.registry.items()]
        # The families in the order of registry.FAMILIES (the order of the first model); the composed workflows
        # and then the control are last.
        order = {family: i for i, family in enumerate(FAMILIES)}
        rows.sort(key=lambda r: (r["control"], r["composed"], order.get(r["family"], len(order))))
        return rows

    def _catalog_row(self, key, row):
        """What one registry entry needs from this session."""
        binary = row["binary_calibration"].lower() == "true"
        areas = row["area_ratios_required"] == "true"
        missing = []
        if binary and not self.calibration:
            missing.append("binary calibration")
        if areas and self.area_ratios is None:
            missing.append("area ratios")
        # Inputs that this driver does not take. The command line tool takes them.
        other = [name for flag, name in _OTHER_INPUTS if row.get(flag) == "true"]
        if row.get("observable", "loadings") != "loadings":
            other.append("a result as loadings (this workflow gives adsorbed compositions)")
        if key in cli.CAMT and self.site_capacity is None:
            missing.append("a shared site capacity")
        if key in supplied.REQUIRED and key not in self.model_inputs:
            missing.append("temperature-specific model parameters")
        if key == "SipsHenry_dry" and cli.wet_components(self.labels):
            missing.append("a dry mixture")
        missing += other
        wilkins_with_binary = key == supplied.WILKINS and (bool(self.calibration) or any(
            choice.get("evidence") == "observed" for choice in self.model_inputs.get(key, {}).values()))
        return {
            "workflow": key, "row": row["row"], "family": row["model_family"], "form": row["model_form"],
            "fit": row["fit"], "binary": binary, "areas": areas, "control": key == cli.CONTROL,
            "activity_label": row["origin_role"] if row["nonideality"] in {"ABC", "Margules"} else "",
            "pure_preset": not (binary or wilkins_with_binary or key == cli.CONTROL),
            "other": bool(other), "temperature": key in temperature_fits.IDS,
            "sources": [u for u in row.get("source_urls", "").split(";") if u], "missing": missing,
            # Primary source for the model or its adsorption application.
            "origin": {"url": row.get("origin_url", ""), "year": row.get("origin_year", ""),
                       "authors": row.get("origin_authors", ""), "role": row.get("origin_role", "")},
            "composed": row.get("composed") == "true",
        }

    def compose(self, rule, pure_1, pure_2, fit):
        """Make a composed workflow (see core/composer.py) and return its catalog entry.

        A combination that is a registered workflow returns the entry of that workflow, with ``registered``.
        """
        key, registered = composer.resolve(rule, pure_1, pure_2, fit)
        if not registered:
            cli.add_composed(key, self.registry, self.available)
        return {**self._catalog_row(key, self.registry[key]), "registered": registered}

    # -------------------------------------------------------------- evaluation

    def evaluate(self, workflows, states, progress=None):
        """Prediction rows in the order of the data points, as written by ``mixisobench predict``."""
        return _drain(self._evaluate_steps(workflows, states, progress))

    def _evaluate_steps(self, workflows, states, progress=None):
        # Generator form of evaluate. It yields after each row, so that a caller can run it in time slices.
        # Each workflow has its own stream of rows. An unexpected error in one workflow then gives a failed row
        # with the error message, and the other workflows continue.
        workflows = cli.select_workflows(list(workflows), self.registry, available=self.available)
        states = list(states)
        total = len(states) * len(workflows)
        rows = []
        streams, failed = {}, {}
        shown = time.perf_counter()
        for index in range(total):
            s, workflow = divmod(index, len(workflows))
            if progress is not None:
                # The first data point fits each workflow, so name the workflow before the fit starts.
                # After the fits, a message goes at most every _PROGRESS_S seconds.
                if index < len(workflows):
                    progress(index, total, workflows[workflow])
                    shown = time.perf_counter()
                elif time.perf_counter() - shown >= _PROGRESS_S:
                    progress(index, total, "")
                    shown = time.perf_counter()
            rows.append(self._row(workflows[workflow], states, s, streams, failed))
            yield
        if progress is not None:
            progress(total, total, "")
        return workflows, rows

    def _row(self, workflow, states, s, streams, failed):
        """The prediction row of one workflow at ``states[s]``, as ``cli.evaluate`` gives it.

        ``streams`` keeps the row stream of each workflow and the index of its next data point. A fit that raised an
        unexpected error stays in ``failed`` for its workflow and temperature, so that it is not repeated.
        """
        state = states[s]
        for (key, temperature), detail in failed.items():
            if key == workflow and abs(temperature - state["T_K"]) <= cli.T_TOL_K:
                return self._failed_row(workflow, state, "fit_failed", detail)
        stream, position = streams.get(workflow, (None, -1))
        if position != s:
            stream = cli.evaluate(self.curves, self.labels, states[s:], [workflow], self.registry, self.available,
                                  self.calibration, self.area_ratios, site_capacity=self.site_capacity,
                                  model_inputs=self.model_inputs, cache=self._cache,
                                  temperature_fit=self.temperature_fit,
                                  reference_temperature=self.reference_temperature, equal_weights=self.equal_weights,
                                  saturation=self.saturation)
        try:
            row = next(stream)
        except Exception as exc:        # a defect in one model must not stop the other workflows
            streams.pop(workflow, None)
            detail = _message(exc)
            if _in_fit(exc):
                failed[workflow, state["T_K"]] = detail
                return self._failed_row(workflow, state, "fit_failed", detail)
            return self._failed_row(workflow, state, "prediction_failed", detail)
        streams[workflow] = (stream, s + 1)
        return row

    def _failed_row(self, workflow, state, status, detail):
        # The fields of a failed row of cli.evaluate.
        return {**state, **self.labels, "workflow": workflow, "scope": self.registry[workflow]["user_data_status"],
                "n_binary_states_supplied": 0, "status": status, "detail": detail}

    def benchmark(self, workflows=None, progress=None):
        """Score the supplied binary data points. The three tables equal the CLI output files."""
        return _drain(self._benchmark_steps(workflows, progress))

    def _benchmark_steps(self, workflows=None, progress=None):
        if not self.states:
            raise ValueError("Load a Binary data table to run a benchmark")
        if not workflows:
            workflows = cli.select_workflows(None, self.registry, bool(self.calibration))
        workflows, rows = yield from self._evaluate_steps(workflows, self.states, progress)
        predictions = _csv_text(cli.PREDICTION_FIELDS, rows)
        scores = {(wf, key): {**dict.fromkeys(cli.SUMMARY_FIELDS, 0), "workflow": wf, "quantity": key}
                  for wf in workflows for key in cli.QUANTITIES}
        for row in rows:
            cli.update_scores(scores, row)
        for score in scores.values():
            for quantity, count in (("mae_mol_kg", "n_mae"), ("mape_pct", "n_mape")):
                score[quantity] = score[quantity] / score[count] if score[count] else ""
        fields, records = common_summary(lambda: csv.DictReader(io.StringIO(predictions)), workflows)
        ranking = {}
        for record in records:
            entry = ranking.setdefault(record["workflow"], {
                "workflow": record["workflow"], "in_common_group": bool(record["in_common_group"]),
                "excluded_reason": record["excluded_reason"], "n_common": record["n_common_supported"],
                "n_states": record["n_states"], "n_supported": record["n_workflow_supported"],
                "n_extrapolated": record["n_workflow_extrapolated"],
                "n_unavailable": (record["n_workflow_outside_without_prediction"]
                                  + record["n_workflow_other_unavailable"]),
                "mae": {}, "mape": {}, "n": {}})
            quantity = record["quantity"]
            entry["mae"][quantity] = record["mae_mol_kg"] if record["mae_mol_kg"] != "" else None
            entry["mape"][quantity] = record["mape_pct"] if record["mape_pct"] != "" else None
            entry["n"][quantity] = record["n_mae"]
            if quantity == "component_mean":
                entry["mae_rank"] = record["mae_rank"] or None
                entry["mape_rank"] = record["mape_rank"] or None
        keep = ("state_id", "T_K", "P_bar_abs", "y1", "workflow", "status", "detail",
                *(f"{q}_pred_mol_kg" for q in cli.QUANTITIES), *cli.REFERENCE.values(),
                *(f"{q}_abs_pct_error" for q in cli.QUANTITIES), *(f"{q}_error_mol_kg" for q in cli.QUANTITIES))
        return _plain({
            "workflows": workflows,
            "predictions_csv": predictions,
            "scores_csv": _csv_text(cli.SUMMARY_FIELDS, scores.values()),
            "comparison_csv": _csv_text(fields, records),
            # Per-data-point detail is for the plots. Large process tables keep to the three CSV texts.
            "rows": [{k: row[k] for k in keep if k in row} for row in rows] if len(rows) <= 40000 else [],
            "rows_omitted": len(rows) > 40000,
            "ranking": list(ranking.values()),
        })

    # ------------------------------------------------------- pure-data analysis

    def _grid_state(self, temperature, name, pressure, y1):
        return {"state_id": name, "T_K": float(temperature), "P_bar_abs": float(pressure), "y1": float(y1)}

    def analyze(self, workflows, temperature, pressures, y1, *, stride=2, n_curve=60, progress=None):
        """Fit the workflows and evaluate them on a (pressure, composition) grid.

        ``temperature`` is one temperature or a list of temperatures (K). Each temperature has
        its own fits, as in the command line tool, and uses the same grid. Returns nothing.
        Results are kept for ``report`` and ``reports``. For each workflow and temperature this
        stores the loading surfaces of both gases, the pure-component limits at the pure-component data
        and on a dense fugacity grid, and the sign test of the Jacobian matrix dq_i/dln f_j at
        every ``stride``-th grid point.
        """
        _drain(self._analyze_steps(workflows, temperature, pressures, y1, stride=stride, n_curve=n_curve,
                                   progress=progress))

    def _analyze_steps(self, workflows, temperature, pressures, y1, *, stride=2, n_curve=60, progress=None):
        temperatures = list(dict.fromkeys(float(t) for t in np.atleast_1d(temperature)))
        if not temperatures:
            raise ValueError("Give one temperature or more")
        pressures = np.asarray(pressures, dtype=float)
        y1 = np.asarray(y1, dtype=float)
        if (pressures.ndim != 1 or y1.ndim != 1 or len(pressures) < 2 or len(y1) < 2
                or not np.isfinite(pressures).all() or not np.isfinite(y1).all()
                or np.any(pressures <= 0) or np.any(np.diff(pressures) <= 0)
                or np.any(y1 < 0) or np.any(y1 > 1) or np.any(np.diff(y1) <= 0)):
            raise ValueError("The grid needs increasing positive pressures and increasing y1 between 0 and 1")
        for value in temperatures:
            if not (self.temperature_fit and math.isfinite(value) and value > 0):
                self.pure_data(value)                               # raises if a temperature has no pure-component data
        self._analyses, self._analysis = {}, None
        done = {}
        for n, value in enumerate(temperatures):
            note = progress
            if progress is not None and len(temperatures) > 1:
                def note(part, whole, label, n=n, value=value):
                    fraction = (n + (part / whole if whole else 0.0)) / len(temperatures)
                    progress(round(1000 * fraction), 1000, f"{label} at {value:g} K" if label else "")
            done[value] = yield from self._analyze_one(workflows, value, pressures, y1, stride, n_curve, note)
        self._analyses, self._analysis = done, done[temperatures[0]]

    def _analyze_one(self, workflows, temperature, pressures, y1, stride, n_curve, progress):
        measured = all(cli.matching_temperature(curve, temperature) is not None for curve in self.curves)
        if measured:
            data = self.pure_data(temperature)
            reference = [(np.full(len(f), float(temperature)), f, q) for f, q in data]
            ranges = [(f[0], f[-1]) for f, _ in data]
        else:
            # A temperature without pure-component data (temperature fit). The pure-component fit error then uses the pure-component data of
            # all temperatures of each gas. The curves use the fugacity range that these temperatures share.
            data, reference, ranges = [], [], []
            for curve in self.curves:
                parts = []
                for t in sorted(curve):
                    f, q = (np.asarray(v, dtype=float) for v in curve[t])
                    keep = f > 0
                    order = np.argsort(f[keep], kind="stable")
                    parts.append((t, f[keep][order], q[keep][order]))
                reference.append((np.concatenate([np.full(len(f), t) for t, f, _ in parts]),
                                  np.concatenate([f for _, f, _ in parts]), np.concatenate([q for _, _, q in parts])))
                lo, hi = max(f[0] for _, f, _ in parts), min(f[-1] for _, f, _ in parts)
                if not hi > lo:
                    lo, hi = min(f[0] for _, f, _ in parts), max(f[-1] for _, f, _ in parts)
                ranges.append((lo, hi))
                data.append((np.array([]), np.array([])))
        states = []
        for i, pressure in enumerate(pressures):
            for j, y in enumerate(y1):
                states.append(self._grid_state(temperature, f"s:{i}:{j}", pressure, y))
        nodes = [(i, j) for i in range(0, len(pressures), stride) for j in range(0, len(y1), stride)
                 if 0 < y1[j] < 1]
        for i, j in nodes:
            f1, f2 = pressures[i] * y1[j], pressures[i] * (1 - y1[j])
            up, down = math.exp(_STEP), math.exp(-_STEP)
            for which, (g1, g2) in enumerate(((f1 * up, f2), (f1 * down, f2), (f1, f2 * up), (f1, f2 * down))):
                states.append(self._grid_state(temperature, f"j:{i}:{j}:{which}", g1 + g2, g1 / (g1 + g2)))
        curve_f = []
        for c, (at, f, _) in enumerate(reference):
            grid = np.geomspace(*ranges[c], n_curve)
            curve_f.append(grid)
            limit = 1.0 if c == 0 else 0.0
            states += [self._grid_state(at[k], f"p:{c}:{k}", v, limit) for k, v in enumerate(f)]
            states += [self._grid_state(temperature, f"c:{c}:{k}", v, limit) for k, v in enumerate(grid)]
        # The measured binary data points at this temperature. They are not grid points. The calibrated consensus
        # compares the models with them.
        binary = [s for s in self.states if abs(s["T_K"] - temperature) <= cli.T_TOL_K and 0 < s["y1"] < 1
                  and s["P_bar_abs"] > 0]
        states += [self._grid_state(temperature, f"m:{k}", s["P_bar_abs"], s["y1"]) for k, s in enumerate(binary)]
        workflows, rows = yield from self._evaluate_steps(workflows, states, progress)

        shape = (len(workflows), len(pressures), len(y1))
        q = np.full((2, *shape), np.nan)
        status = np.full(shape, FAILED, dtype=int)
        detail = {}
        wilkins_choice = {}
        wilkins_ranges = {}
        perturbed = np.full((len(workflows), len(pressures), len(y1), 4, 2), np.nan)   # [..., perturbation, component]
        pure_at_data = [np.full((len(workflows), len(f)), np.nan) for _, f, _ in reference]
        pure_curve = [np.full((len(workflows), n_curve), np.nan) for _ in data]
        q_binary = np.full((2, len(workflows), len(binary)), np.nan)
        index = {wf: n for n, wf in enumerate(workflows)}
        codes = {"ok": OK, "extrapolated": EXTRAPOLATED, "outside_pure_range": NO_PREDICTION,
                 "selection_pending": SELECTION_PENDING}
        for row in rows:
            w = index[row["workflow"]]
            kind, *where = row["state_id"].split(":")
            q1, q2 = _number(row, "q1_pred_mol_kg"), _number(row, "q2_pred_mol_kg")
            if kind == "s":
                i, j = map(int, where)
                if row["workflow"] == "Wilkins_selected":
                    if not wilkins_choice and row.get("wilkins_pure_basis"):
                        wilkins_choice = {field: row.get(field, "") for field in _WILKINS_RECORDED}
                    if row["status"] == "selection_pending" and row.get("wilkins_candidates"):
                        if not wilkins_ranges:
                            wilkins_ranges = {field: np.full(shape[1:], np.nan) for field in _WILKINS_BOUNDS}
                            wilkins_ranges["wilkins_candidates"] = np.full(shape[1:], "", dtype=object)
                        for field in _WILKINS_BOUNDS:
                            wilkins_ranges[field][i, j] = _number(row, field)
                        wilkins_ranges["wilkins_candidates"][i, j] = row.get("wilkins_candidates", "")
                q[0, w, i, j], q[1, w, i, j] = q1, q2
                status[w, i, j] = codes.get(row["status"], FAILED)
                if status[w, i, j] >= FAILED and row["workflow"] not in detail:
                    detail[row["workflow"]] = f"{row['status']}: {row.get('detail', '')}".strip(": ")
            elif kind == "j":
                i, j, which = map(int, where)
                perturbed[w, i, j, which] = q1, q2
            elif kind == "m":
                if row["status"] in ("ok", "extrapolated"):
                    q_binary[:, w, int(where[0])] = q1, q2
            else:
                c, k = map(int, where)
                target = pure_at_data if kind == "p" else pure_curve
                target[c][w, k] = q1 if c == 0 else q2
                if kind == "p" and row["status"] not in codes and row["workflow"] not in detail:
                    detail[row["workflow"]] = f"{row['status']}: {row.get('detail', '')}".strip(": ")

        nrmse = np.full((len(workflows), 2), np.nan)
        for c, (_, _, loading) in enumerate(reference):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                nrmse[:, c] = 100 * np.sqrt(np.mean((pure_at_data[c] - loading) ** 2, axis=1)) / loading.max()

        if not measured:
            # The reference points are at the measured temperatures, where each workflow has a fit. Only a
            # workflow with a temperature term has a pure-component fit error at this temperature.
            for w, workflow in enumerate(workflows):
                if not self._has_term(workflow):
                    nrmse[w] = np.nan
                    pure_curve[0][w] = pure_curve[1][w] = np.nan

        # Jacobian matrix J_ij = dq_i/dln f_j by central differences. Test its symmetric part.
        negative = np.zeros(shape, dtype=bool)
        asymmetric = np.zeros(shape, dtype=bool)
        asymmetry = np.full(shape, np.nan)
        checked = np.zeros(shape, dtype=bool)
        for i, j in nodes:
            moved = perturbed[:, i, j]                                 # workflow x (f1 up, f1 down, f2 up, f2 down) x n
            jac = np.stack([moved[:, 0] - moved[:, 1], moved[:, 2] - moved[:, 3]], axis=2) / (2 * _STEP)   # [w, n_i, f_j]
            finite = np.isfinite(jac).all(axis=(1, 2))
            sym = 0.5 * (jac + np.swapaxes(jac, 1, 2))
            for w in np.flatnonzero(finite):
                lowest = np.linalg.eigvalsh(sym[w])[0]
                scale = np.abs(jac[w]).max()
                checked[w, i, j] = True
                negative[w, i, j] = lowest < -_EIGEN_TOL * scale
                if scale > 0:
                    asymmetry[w, i, j] = abs(jac[w, 0, 1] - jac[w, 1, 0]) / scale
                    asymmetric[w, i, j] = asymmetry[w, i, j] > _SYMMETRY_TOL
        return {
            "temperature": float(temperature), "workflows": workflows, "P": pressures, "y1": y1, "q": q,
            "status": status, "detail": detail, "nrmse": nrmse, "negative": negative, "checked": checked,
            "asymmetric": asymmetric, "asymmetry": asymmetry,
            "wilkins_choice": wilkins_choice, "wilkins_ranges": wilkins_ranges,
            "data": data, "curve_f": curve_f, "pure_curve": pure_curve, "measured": measured,
            "pure_at_data": pure_at_data if measured else [np.empty((len(workflows), 0)) for _ in data],
            "binary": binary, "q_binary": q_binary,
        }

    def _select(self, temperature=None):
        if not self._analyses:
            raise ValueError("Run the analysis first")
        if temperature is None:
            return self._analysis
        for value, analysis in self._analyses.items():
            if abs(value - float(temperature)) <= cli.T_TOL_K:
                return analysis
        raise ValueError(f"The analysis has no temperature {temperature} K")

    def _screen(self, a, factor, floor, overrides, nrmse_limit=False, gibbs_check=False):
        errors = a["nrmse"]
        n_errors = np.count_nonzero(~np.isnan(errors), axis=1)
        fit = np.divide(np.nansum(errors, axis=1), n_errors, out=np.full(len(errors), np.nan), where=n_errors > 0)
        runnable = [w for w, wf in enumerate(a["workflows"]) if np.isfinite(fit[w])]
        # The reference is the best fitted pure-component isotherm equation. A workflow that takes the pure-component tables has no fit
        # error, and Wilkins_selected selects its pure-component isotherm equations.
        fixed = [w for w in runnable
                 if a["workflows"][w] != "Wilkins_selected" and a["workflows"][w] not in cli.TABULATED_PURE]
        best = float(np.min(fit[fixed or runnable])) if runnable else math.nan
        limit = max(factor * best, floor) if runnable else math.nan
        table = []
        for w, wf in enumerate(a["workflows"]):
            n = a["status"][w].size
            failed = int((a["status"][w] >= FAILED).sum())
            reasons = []
            if not np.isfinite(fit[w]):
                reasons.append(a["detail"].get(wf, "no pure-component limit"))
            else:
                if failed:
                    reasons.append(f"no valid prediction at {failed} of {n} grid points"
                                   + (f" ({a['detail'][wf]})" if wf in a["detail"] else ""))
                elif not np.isfinite(a["q"][:, w]).all(axis=0).any():
                    # A workflow that reproduces the pure-component tables gives no value where it needs the tables outside
                    # their range. With no value at any grid point, it adds nothing to the consensus.
                    reasons.append("no value at any grid point: the pure-component data do not cover the loadings "
                                   "that the workflow needs")
                if a["negative"][w].any():
                    reasons.append(f"negative eigenvalue at {int(a['negative'][w].sum())} of "
                                   f"{int(a['checked'][w].sum())} tested grid points")
                if gibbs_check and a["asymmetric"][w].any():
                    reasons.append(f"Jacobian matrix not symmetric (Gibbs adsorption equation) at "
                                   f"{int(a['asymmetric'][w].sum())} of {int(a['checked'][w].sum())} tested grid points")
                if nrmse_limit and fit[w] > limit:
                    reasons.append(f"NRMSE of the pure-component fit {fit[w]:.2f}% above the limit {limit:.2f}%")
            retained = not reasons
            if wf in overrides:
                retained = bool(overrides[wf])
            table.append({
                "workflow": wf, "form": self.registry[wf]["model_form"], "family": self.registry[wf]["model_family"],
                "origin": {"url": self.registry[wf].get("origin_url", ""), "year": self.registry[wf].get("origin_year", ""),
                           "authors": self.registry[wf].get("origin_authors", "")},
                "nrmse": a["nrmse"][w], "nrmse_mean": fit[w], "n_states": n, "n_failed": failed,
                "n_extrapolated": int(np.isin(a["status"][w], (EXTRAPOLATED, NO_PREDICTION)).sum()),
                "n_negative": int(a["negative"][w].sum()), "n_checked": int(a["checked"][w].sum()),
                "n_asymmetric": int(a["asymmetric"][w].sum()),
                "max_asymmetry": (float(np.nanmax(a["asymmetry"][w])) if np.isfinite(a["asymmetry"][w]).any()
                                  else None),
                "composed": self.registry[wf].get("composed") == "true",
                "reasons": reasons, "retained": retained, "overridden": wf in overrides,
                "energy": self._energy(wf), "heat": self._heat(wf),
            })
        return table, limit, best

    def _has_term(self, workflow):
        """Does the fit of this workflow have a temperature term in this session?"""
        return cli.has_temperature_term(self.temperature_fit or None, workflow)

    def _energy(self, workflow):
        """dU in kJ/mol of each gas and site, for a workflow that was fitted with site energies."""
        model = self._cache.get("trained", {}).get((workflow, "temperature"))
        return model.delta_u() if isinstance(model, temperature_fits.TemperatureModel) else None

    def _heat(self, workflow):
        """The heat fit of a workflow: dH in kJ/mol and the RMSE of theta for each gas, and the fitted theta."""
        model = self._cache.get("trained", {}).get((workflow, "heat"))
        if not isinstance(model, heatfit.HeatModel):
            return None
        return {"delta_h": model.delta_h, "rmse": model.rmse, "t_ref": model.t_ref, "refitted": model.refitted,
                "theta": [[{"T": t, "theta": v} for t, v in gas] for gas in model.factors]}

    def report(self, *, temperature=None, factor=2.0, floor=1.0, nrmse_limit=False, overrides=None, n_suggest=6,
               uncertainty=(10.0, 10.0), binary_states=None, gibbs_check=False, composed_votes=False):
        """Screen the analyzed workflows at one temperature and summarize the retained ones.

        Without ``temperature`` this is the first temperature of the last analysis.

        A workflow passes the stability test of screening if its calculation fails at no grid point
        and its Jacobian matrix has no negative eigenvalue at the tested grid points. A workflow that
        reproduces the pure-component tables gives no value at a grid point that needs the tables outside their range.
        A workflow that gives no value at any grid point is not retained. With
        ``nrmse_limit``, a workflow also needs a mean NRMSE of the pure-component fit of at most
        max(factor x best NRMSE, floor in percent). The best NRMSE is the smallest value among the
        workflows that fit an equation to the pure-component data: the workflows in ``cli.TABULATED_PURE``
        reproduce the pure-component tables and do not set it. The limit is off by default, because on the
        measured example a small pure-component fit error did not go with a small error in the mixture.
        ``overrides`` maps workflow IDs to True or False and takes precedence.

        Each workflow also gets the symmetry test of its Jacobian matrix: the Gibbs adsorption equation
        makes dq_1/dln f_2 equal to dq_2/dln f_1. ``n_asymmetric`` counts the tested grid points where the two
        differ by more than _SYMMETRY_TOL of the largest element. With ``gibbs_check``, a workflow with such a
        grid point does not pass screening. The test is off by default.

        A composed workflow (core/composer.py) passes screening as the others do, but it does not enter the
        consensus unless ``composed_votes``. It then counts with the model of its mixture model.

        The consensus surface is the median over models of the median over the retained
        workflows of each model, so that a form with many variants has the same weight. Agreement between
        forms is not evidence of accuracy.

        The consensus selectivity uses the same median over models on the selectivity (q1/q2)/(y1/y2) of each
        workflow, in the logarithm of the selectivity, and its band is the 16th to 84th percentile
        of the model medians. It is not the selectivity of the consensus loadings, which comes from
        two medians that each workflow enters separately. ``at_states`` gives the consensus and its
        band at the measured binary data points of this temperature, with the measured values.

        ``iast`` compares the selectivity of each IAST workflow with the consensus band (see ``_iast``).

        If the session has measured binary data points at this temperature, ``calibrated`` gives the
        consensus with weights of the forms from these data points (see ``_calibrate``). ``uncertainty``
        is the relative uncertainty of the measured loadings of the two gases, in percent.
        ``binary_states`` limits the measured data points to these state IDs.
        """
        a = self._select(temperature)
        table, limit, best = self._screen(a, float(factor), float(floor), dict(overrides or {}), bool(nrmse_limit),
                                          bool(gibbs_check))
        retained = [n for n, row in enumerate(table) if row["retained"]]
        forms = {}
        voters = [n for n in retained if table[n]["workflow"] != "Wilkins_selected"
                  and (composed_votes or not table[n]["composed"])]
        for n in voters:
            forms.setdefault(table[n]["form"], []).append(n)
        shape = a["q"].shape[2:]
        consensus = np.full((2, *shape), np.nan)
        spread = np.full((2, *shape), np.nan)
        low = np.full((2, *shape), np.nan)
        high = np.full((2, *shape), np.nan)
        distance = np.full(len(table), np.nan)
        coverage = np.zeros(len(table))
        selectivity = {key: np.full(shape, np.nan) for key in ("S", "low", "high")}
        binary = a.get("binary") or []
        y_binary = np.array([s["y1"] for s in binary], dtype=float)
        at_states = []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            if forms:
                by_form = np.stack([np.nanmedian(a["q"][:, members], axis=1) for members in forms.values()], axis=1)
                consensus = np.nanmedian(by_form, axis=1)
                low, high = np.nanpercentile(by_form, [16, 84], axis=1)
                spread = 100 * (high - low) / (2 * consensus)
                log_s = np.log(_selectivity(a["q"], a["y1"]))                  # workflow x P x y
                s_form = np.stack([np.nanmedian(log_s[members], axis=0) for members in forms.values()])
                selectivity["S"] = np.exp(np.nanmedian(s_form, axis=0))
                selectivity["low"], selectivity["high"] = np.exp(np.nanpercentile(s_form, [16, 84], axis=0))
                if binary:
                    # The same medians at the measured binary data points.
                    qb = a["q_binary"]                                         # gas x workflow x data point
                    qb_form = np.stack([np.nanmedian(qb[:, members], axis=1) for members in forms.values()], axis=1)
                    qb_mid = np.nanmedian(qb_form, axis=1)
                    qb_low, qb_high = np.nanpercentile(qb_form, [16, 84], axis=1)
                    sb_form = np.stack([np.nanmedian(np.log(_selectivity(qb[:, members], y_binary)), axis=0)
                                        for members in forms.values()])
                    sb_mid = np.exp(np.nanmedian(sb_form, axis=0))
                    sb_low, sb_high = np.exp(np.nanpercentile(sb_form, [16, 84], axis=0))
                    measured = np.array([[s.get(cli.REFERENCE[key], np.nan) for s in binary] for key in ("q1", "q2")],
                                        dtype=float)
                    s_measured = _selectivity(measured, y_binary)
                    for k, s in enumerate(binary):
                        at_states.append({
                            "state_id": s["state_id"], "P": s["P_bar_abs"], "y1": s["y1"],
                            "q1": qb_mid[0, k], "q2": qb_mid[1, k], "q1_range": [qb_low[0, k], qb_high[0, k]],
                            "q2_range": [qb_low[1, k], qb_high[1, k]], "S": sb_mid[k], "S_range": [sb_low[k], sb_high[k]],
                            "q1_ref": measured[0, k], "q2_ref": measured[1, k], "S_ref": s_measured[k],
                        })
            valid = np.isfinite(consensus).all(axis=0) & (consensus > 0).all(axis=0)
            if valid.any():
                relative = 100 * np.abs(a["q"] - consensus[:, None]) / consensus[:, None]
                mean_rel = relative.mean(axis=0)                       # workflow x P x y
                for w in range(len(table)):
                    use = valid & np.isfinite(mean_rel[w])
                    coverage[w] = use.sum() / valid.sum()
                    if use.any():
                        distance[w] = mean_rel[w][use].mean()
            combined = np.nanmean(spread, axis=0) if forms else np.full(shape, np.nan)
        representative = None
        candidates = [n for n in voters if coverage[n] >= 0.95 and np.isfinite(distance[n])]
        if candidates:
            representative = table[min(candidates, key=lambda n: distance[n])]["workflow"]
        for n, row in enumerate(table):
            row["distance"], row["coverage"] = distance[n], coverage[n]
        calibrated = self._calibrate(a, table, forms, voters, uncertainty, binary_states)
        iast = self._iast(a, table, selectivity, at_states)

        finite = combined[np.isfinite(combined)]
        return _plain({
            "temperature": a["temperature"], "workflows": a["workflows"], "P": a["P"], "y1": a["y1"],
            "measured": a["measured"], "temperature_fit": self.temperature_fit,
            "wilkins_choice": a["wilkins_choice"], "wilkins_ranges": a["wilkins_ranges"],
            "reference_temperature": self.reference_temperature,
            "q1": a["q"][0], "q2": a["q"][1], "status": a["status"], "negative": a["negative"],
            "table": table, "limit": limit, "best_nrmse": best, "factor": factor, "floor": floor,
            "nrmse_limit": bool(nrmse_limit), "calibrated": calibrated, "gibbs_check": bool(gibbs_check),
            "composed_votes": bool(composed_votes), "symmetry_tol": _SYMMETRY_TOL,
            "forms": {form: [table[n]["workflow"] for n in members] for form, members in forms.items()},
            "consensus": {"q1": consensus[0], "q2": consensus[1], "low": low, "high": high,
                          "spread": combined, "spread_1": spread[0], "spread_2": spread[1],
                          "selectivity": selectivity, "at_states": at_states},
            "representative": representative, "iast": iast,
            "spread_summary": ({"median": float(np.median(finite)), "max": float(finite.max()),
                                "fraction_below_5": float((finite < 5).mean())} if finite.size else None),
            "suggestions": self._suggest(a, combined, low, high, n_suggest),
            "pure": [{"f": f, "q": loading, "curve_f": a["curve_f"][c], "curve": a["pure_curve"][c],
                      "at_data": a["pure_at_data"][c]} for c, (f, loading) in enumerate(a["data"])],
        })

    def _iast(self, a, table, selectivity, at_states):
        """The selectivity of each IAST workflow of the analysis with the consensus band of the selectivity.

        Experimental papers mostly report the IAST selectivity. This summary gives it with the band of the retained
        models, so that one result shows whether the pure-component isotherms settle the selectivity. IAST is one of the
        forms in the consensus. A workflow with binary calibration is not included.

        For each IAST workflow: the selectivity S at the grid points, and the number of grid points where S and the
        band have values (``n``) and where S is inside the band, above it or below it. ``ratio_median`` is the median
        of S over the consensus selectivity. At the measured binary data points with a measured selectivity,
        ``error_ln`` is the mean of |ln(S / S measured)| of the workflow and ``error_ln_consensus`` that of the
        consensus at the same data points. ``band_factor`` is the median and the largest ratio of the 84th to the
        16th percentile of the selectivity over the grid points. ``default`` is the workflow to show first.
        """
        y = np.asarray(a["y1"], dtype=float)
        low = np.asarray(selectivity["low"], dtype=float)
        high = np.asarray(selectivity["high"], dtype=float)
        middle = np.asarray(selectivity["S"], dtype=float)
        tol = 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            band = np.isfinite(low) & np.isfinite(high) & (low > 0)
            factor = np.where(band, high / low, np.nan)
        binary = a.get("binary") or []
        y_binary = np.array([s["y1"] for s in binary], dtype=float)
        measured = (_selectivity(np.array([[s.get(cli.REFERENCE[key], np.nan) for s in binary] for key in ("q1", "q2")],
                                          dtype=float), y_binary) if binary else np.zeros(0))
        consensus_at = np.array([np.nan if s["S"] is None else s["S"] for s in _plain(at_states)], dtype=float)
        if consensus_at.size != measured.size:
            consensus_at = np.full(measured.size, np.nan)
        rows = []
        for n, row in enumerate(table):
            entry = self.registry[row["workflow"]]
            if entry["model_form"] != _IAST_FORM or entry.get("binary_calibration") == "true":
                continue
            s = _selectivity(a["q"][:, n], y)                                    # P x y
            use = band & np.isfinite(s)
            above = use & (s > high * (1 + tol))
            below = use & (s < low * (1 - tol))
            with np.errstate(divide="ignore", invalid="ignore"):
                ratio = s / middle
            ratio = ratio[use & np.isfinite(ratio) & (ratio > 0)]
            error, error_consensus, at = None, None, []
            if binary:
                s_at = _selectivity(a["q_binary"][:, n], y_binary)
                at = [{"state_id": state["state_id"], "P": state["P_bar_abs"], "y1": state["y1"], "S": s_at[k],
                       "S_ref": measured[k]} for k, state in enumerate(binary)]
                with np.errstate(divide="ignore", invalid="ignore"):
                    own = np.abs(np.log(s_at / measured))
                    other = np.abs(np.log(consensus_at / measured))
                both = np.isfinite(own) & np.isfinite(other)
                if np.isfinite(own).any():
                    error = float(np.mean(own[np.isfinite(own)]))
                if both.any():
                    error, error_consensus = float(np.mean(own[both])), float(np.mean(other[both]))
            rows.append({
                "workflow": row["workflow"], "fit": entry.get("fit", ""), "retained": row["retained"],
                "reasons": row["reasons"], "S": s, "n": int(use.sum()),
                "inside": int((use & ~above & ~below).sum()), "above": int(above.sum()), "below": int(below.sum()),
                "ratio_median": float(np.median(ratio)) if ratio.size else None,
                "at_states": at, "error_ln": error, "error_ln_consensus": error_consensus,
            })
        names = [r["workflow"] for r in rows if np.isfinite(r["S"]).any()]
        default = next((wf for wf in _IAST_FIRST if wf in names), names[0] if names else None)
        finite = factor[np.isfinite(factor)]
        return {"default": default, "workflows": rows,
                "band_factor": ({"median": float(np.median(finite)), "max": float(finite.max())}
                                if finite.size else None)}

    def iast_band_csv(self, workflow=None, *, temperature=None, factor=2.0, floor=1.0, nrmse_limit=False,
                      overrides=None, gibbs_check=False, composed_votes=False):
        """The selectivity of one IAST workflow with the consensus band, as CSV text.

        Without ``workflow`` the table has the IAST workflow that the summary shows first. ``position`` is inside,
        above or below the band, and empty where the workflow or the band has no value. Without ``temperature``
        the table has the rows of every analyzed temperature.
        """
        self._select(temperature)
        temperatures = sorted(self._analyses) if temperature is None else [temperature]
        fields = ["material", "component_1", "component_2", "T_K", "P_bar_abs", "y1", "f1_bar", "f2_bar",
                  "workflow", "retained", "q1_mol_kg", "q2_mol_kg", "selectivity_iast", "selectivity_consensus",
                  "selectivity_low", "selectivity_high", "band_factor", "position"]
        rows = []
        tol = 1e-12
        for value in temperatures:
            report = self.report(temperature=value, factor=factor, floor=floor, nrmse_limit=nrmse_limit,
                                 overrides=overrides, n_suggest=0, gibbs_check=gibbs_check,
                                 composed_votes=composed_votes)
            iast = report["iast"]
            name = workflow or iast["default"]
            entry = next((r for r in iast["workflows"] if r["workflow"] == name), None)
            if entry is None:
                raise ValueError(f"No IAST workflow {name or ''} in the analysis at {report['temperature']} K".replace("  ", " "))
            w = report["workflows"].index(name)
            sel = report["consensus"]["selectivity"]
            for i, pressure in enumerate(report["P"]):
                for j, y in enumerate(report["y1"]):
                    s, low, high = entry["S"][i][j], sel["low"][i][j], sel["high"][i][j]
                    position = ""
                    if s is not None and low is not None and high is not None:
                        position = "above" if s > high * (1 + tol) else "below" if s < low * (1 - tol) else "inside"
                    cell = lambda x: "" if x is None else x
                    rows.append({**self.labels, "T_K": report["temperature"], "P_bar_abs": pressure, "y1": y,
                                 "f1_bar": pressure * y, "f2_bar": pressure * (1 - y), "workflow": name,
                                 "retained": "true" if entry["retained"] else "false",
                                 "q1_mol_kg": cell(report["q1"][w][i][j]), "q2_mol_kg": cell(report["q2"][w][i][j]),
                                 "selectivity_iast": cell(s), "selectivity_consensus": cell(sel["S"][i][j]),
                                 "selectivity_low": cell(low), "selectivity_high": cell(high),
                                 "band_factor": "" if low is None or high is None or low <= 0 else high / low,
                                 "position": position})
        return _csv_text(fields, rows)

    def _calibrate(self, a, table, forms, voters, uncertainty, binary_states):
        """The consensus with weights of the retained workflows from the measured binary data points.

        For workflow w, gas i and measured data point k, r = ln(q_iw,k / q_i,k) is the misfit of the prediction to the
        measured loading q. With the relative uncertainty s_i of gas i, the weight of w is proportional to
        p_w exp(-1/2 sum_i,k (r / s_i)**2). The prior p_w is 1/n_F for the n_F retained workflows of its form F, so
        that each model has the same prior weight and the data can still select a variant within
        a form. The calibrated surface is the weighted geometric mean of the predictions, and the band is the
        weighted 16th to 84th percentile. The calibrated selectivity combines the selectivity of each workflow in
        the same way, with the band found in the logarithm of the selectivity. A workflow without a value at a
        measured data point with a reference has no weight. The leave-one-out error uses the weights from all other
        data points for each data point in turn.
        Returns None without measured data points at this temperature.
        """
        binary = a.get("binary") or []
        use = None if binary_states is None else {str(s) for s in binary_states}
        picked = [k for k, s in enumerate(binary) if use is None or str(s["state_id"]) in use]
        if not forms or not picked:
            return None
        sigma = np.asarray(uncertainty, dtype=float).reshape(2) / 100.0
        if not (np.isfinite(sigma).all() and (sigma > 0).all()):
            raise ValueError("The uncertainty of each gas must be a positive number (percent)")
        members = list(voters)
        size = {form: len(group) for form, group in forms.items()}
        prior = np.array([1.0 / size[table[n]["form"]] for n in members])
        at = a["q_binary"][:, members][:, :, picked]                             # gas x workflow x data point
        grid = a["q"][:, members]                                                # gas x workflow x P x y
        ref = np.array([[binary[k].get(cli.REFERENCE[q], np.nan) for k in picked] for q in ("q1", "q2")], float)
        usable = np.isfinite(ref) & (ref > 0)                                    # gas x data point
        if not usable.any():
            return None
        present = np.isfinite(at) & (at > 0)
        complete = np.all(present | ~usable[:, None, :], axis=(0, 2))            # a value at each used data point
        if not complete.any():
            return None
        both = usable[:, None, :] & present
        misfit = np.zeros_like(at)
        misfit[both] = np.log(at[both] / np.broadcast_to(ref[:, None, :], at.shape)[both])

        def weights(states):
            chi2 = np.sum((misfit[:, :, states] / sigma[:, None, None]) ** 2, axis=(0, 2))
            log_w = np.where(complete, np.log(prior) - 0.5 * chi2, -np.inf)
            w = np.exp(log_w - log_w[complete].max())
            return w / w.sum()

        def combine(values, w):
            # Weighted geometric mean over the workflows (axis 1) of the positive finite values.
            with np.errstate(divide="ignore", invalid="ignore"):
                logs = np.log(np.where(values > 0, values, np.nan))
            wt = np.where(np.isfinite(logs), w.reshape((1, -1) + (1,) * (values.ndim - 2)), 0.0)
            total = wt.sum(axis=1)
            mean = np.nansum(wt * np.nan_to_num(logs), axis=1) / np.where(total > 0, total, 1.0)
            return np.where(total > 0, np.exp(mean), np.nan)

        w = weights(list(range(len(picked))))
        surface = combine(grid, w)                                               # gas x P x y
        bands = [_weighted_band(grid[c], w) for c in range(2)]
        low, high = np.stack([b[0] for b in bands]), np.stack([b[1] for b in bands])
        # The selectivity of each workflow, combined with the same weights: the weighted geometric mean and the
        # weighted 16th to 84th percentile in the logarithm of the selectivity.
        s_grid = _selectivity(grid, a["y1"])                                     # workflow x P x y
        s_surface = combine(s_grid[None], w)[0]
        s_low, s_high = _weighted_band(s_grid, w, log=True)
        y_picked = np.array([binary[k]["y1"] for k in picked], dtype=float)
        s_at = _selectivity(at, y_picked)                                        # workflow x data point
        s_ref = _selectivity(ref, y_picked)                                      # data point
        # Hold out one data point: the weights from the other data points predict the held-out data point.
        held = np.full((2, len(picked)), np.nan)
        s_held = np.full(len(picked), np.nan)
        if len(picked) > 1:
            for k in range(len(picked)):
                others = weights([j for j in range(len(picked)) if j != k])
                held[:, k] = combine(at[:, :, k:k + 1], others)[:, 0]
                s_held[k] = combine(s_at[None, :, k:k + 1], others)[0, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            held_error = np.where(usable, 100 * np.abs(held - ref) / ref, np.nan)
            own_error = np.where(both, 100 * np.abs(at - ref[:, None, :]) / ref[:, None, :], np.nan)
            s_held_error = np.where(np.isfinite(s_ref), 100 * np.abs(s_held - s_ref) / s_ref, np.nan)
        mean = lambda x: float(np.nanmean(x)) if np.isfinite(x).any() else None
        # The retained workflow closest to the calibrated surface.
        closest, best_distance = None, math.inf
        valid = np.isfinite(surface).all(axis=0) & (surface > 0).all(axis=0)
        if valid.any():
            with np.errstate(divide="ignore", invalid="ignore"):
                relative = (100 * np.abs(grid - surface[:, None]) / surface[:, None]).mean(axis=0)
            for m, n in enumerate(members):
                keep = valid & np.isfinite(relative[m])
                if keep.sum() >= 0.95 * valid.sum() and relative[m][keep].mean() < best_distance:
                    closest, best_distance = table[n]["workflow"], float(relative[m][keep].mean())
        by_form = {}
        for m, n in enumerate(members):
            by_form.setdefault(table[n]["form"], 0.0)
            by_form[table[n]["form"]] += float(w[m])
        workflows = [{"workflow": table[n]["workflow"], "form": table[n]["form"], "weight": float(w[m]),
                      "error": [mean(own_error[c, m]) for c in range(2)], "complete": bool(complete[m])}
                     for m, n in enumerate(members)]
        workflows.sort(key=lambda row: -row["weight"])
        return {
            "states": [{"state_id": binary[k]["state_id"], "P": binary[k]["P_bar_abs"], "y1": binary[k]["y1"],
                        "q1": binary[k].get(cli.REFERENCE["q1"]), "q2": binary[k].get(cli.REFERENCE["q2"])}
                       for k in picked],
            "uncertainty": [float(v) for v in 100 * sigma],
            "forms": sorted(({"form": f, "weight": v} for f, v in by_form.items()), key=lambda row: -row["weight"]),
            "workflows": workflows, "n_effective": float(1.0 / np.sum(w ** 2)),
            "q1": surface[0], "q2": surface[1], "low": low, "high": high,
            "selectivity": {"S": s_surface, "low": s_low, "high": s_high},
            "representative": closest, "representative_distance": best_distance if closest else None,
            "leave_one_out": [mean(held_error[c]) for c in range(2)],
            "leave_one_out_selectivity": mean(s_held_error),
            "held_out": held, "held_out_selectivity": s_held,
        }

    def reports(self, *, factor=2.0, floor=1.0, nrmse_limit=False, overrides=None, n_suggest=6,
                uncertainty=(10.0, 10.0), binary_states=None, gibbs_check=False, composed_votes=False):
        """The report at each analyzed temperature, and screening across the temperatures.

        A process uses one model over its temperature range. ``across`` therefore lists, for each
        workflow, the temperatures at which it passes screening and its mean distance to the
        consensus. ``across["representative"]`` is the workflow that passes at every temperature
        and is closest to the consensus on average.
        """
        if not self._analyses:
            raise ValueError("Run the analysis first")
        temperatures = sorted(self._analyses)
        each = [self.report(temperature=t, factor=factor, floor=floor, nrmse_limit=nrmse_limit, overrides=overrides,
                            n_suggest=n_suggest, uncertainty=uncertainty, binary_states=binary_states,
                            gibbs_check=gibbs_check, composed_votes=composed_votes)
                for t in temperatures]
        rows = []
        for w, workflow in enumerate(each[0]["workflows"]):
            entries = [report["table"][w] for report in each]
            distances = [entry["distance"] for entry in entries]
            complete = all(d is not None for d in distances) and all(entry["coverage"] >= 0.95 for entry in entries)
            rows.append({
                "workflow": workflow, "retained": [entry["retained"] for entry in entries],
                "n_retained": sum(entry["retained"] for entry in entries), "distance": distances,
                "distance_mean": sum(distances) / len(distances) if complete else None,
            })
        everywhere = [row for row in rows if row["n_retained"] == len(temperatures)]
        candidates = [row for row in everywhere if row["distance_mean"] is not None and row["workflow"] != "Wilkins_selected"]
        return {
            "temperatures": temperatures, "reports": each,
            "across": {
                "workflows": rows, "n_everywhere": len(everywhere),
                "representative": min(candidates, key=lambda row: row["distance_mean"])["workflow"] if candidates else None,
            },
        }

    def _suggest(self, a, spread, low, high, count):
        """Grid points where the retained models disagree most, spread over the composition axis."""
        n_p, n_y = spread.shape
        ranked = sorted(((spread[i, j], i, j) for i in range(n_p) for j in range(n_y)
                         if np.isfinite(spread[i, j]) and 0 < a["y1"][j] < 1), reverse=True)
        if not ranked or count <= 0:
            return []
        chosen = []

        def far(i, j):
            return all(max(abs(i - a_), abs(j - b_)) >= 2 for _, a_, b_ in chosen)

        bands = np.array_split(np.arange(n_y), min(3, count, n_y))
        for band in bands:                       # one grid point in each composition band first
            for value, i, j in ranked:
                if j in band and far(i, j):
                    chosen.append((value, i, j))
                    break
        for value, i, j in ranked:               # then by spread, keeping grid points apart
            if len(chosen) >= count:
                break
            if far(i, j):
                chosen.append((value, i, j))
        chosen.sort(reverse=True)
        return [{"P": a["P"][i], "y1": a["y1"][j], "spread": value,
                 "q1_range": [low[0, i, j], high[0, i, j]], "q2_range": [low[1, i, j], high[1, i, j]]}
                for value, i, j in chosen[:count]]

    def surface_csv(self, workflow=None, *, temperature=None, factor=2.0, floor=1.0, nrmse_limit=False, overrides=None,
                    uncertainty=(10.0, 10.0), binary_states=None, calibrated=False, gibbs_check=False,
                    composed_votes=False):
        """One workflow's surface, or the consensus surface if no workflow is named, as CSV text.

        With ``calibrated`` and no workflow, the table has the calibrated consensus. The consensus and the
        calibrated consensus also have the 16th to 84th percentile of each loading and of the selectivity.

        Without ``temperature`` the table has the rows of every analyzed temperature.
        """
        self._select(temperature)
        temperatures = sorted(self._analyses) if temperature is None else [temperature]
        fields = ["material", "component_1", "component_2", "T_K", "P_bar_abs", "y1", "f1_bar", "f2_bar",
                  "source", "q1_mol_kg", "q2_mol_kg", "q1_low_mol_kg", "q1_high_mol_kg", "q2_low_mol_kg", "q2_high_mol_kg",
                  "selectivity", "selectivity_low", "selectivity_high", "status"]
        if workflow == "Wilkins_selected":
            fields += [*_WILKINS_RECORDED, *_WILKINS_BOUNDS, "wilkins_candidates"]
        names = {OK: "ok", EXTRAPOLATED: "extrapolated", NO_PREDICTION: "outside_pure_range",
                 FAILED: "unavailable", SELECTION_PENDING: "selection_pending"}
        rows = []
        for value in temperatures:
            report = self.report(temperature=value, factor=factor, floor=floor, nrmse_limit=nrmse_limit,
                                 overrides=overrides, n_suggest=0, uncertainty=uncertainty, binary_states=binary_states,
                                 gibbs_check=gibbs_check, composed_votes=composed_votes)
            if workflow is None and calibrated:
                if not report["calibrated"]:
                    raise ValueError(f"No calibrated consensus at {report['temperature']} K: it needs measured binary data points")
                q1, q2 = report["calibrated"]["q1"], report["calibrated"]["q2"]
                band = (report["calibrated"]["low"], report["calibrated"]["high"])
                sel = report["calibrated"]["selectivity"]
                source, status = "calibrated consensus", None
            elif workflow is None:
                q1, q2 = report["consensus"]["q1"], report["consensus"]["q2"]
                band = (report["consensus"]["low"], report["consensus"]["high"])
                sel = report["consensus"]["selectivity"]
                source, status = "consensus", None
            else:
                if workflow not in report["workflows"]:
                    raise ValueError(f"{workflow} is not part of the analysis")
                w = report["workflows"].index(workflow)
                q1, q2, status, source = report["q1"][w], report["q2"][w], report["status"][w], workflow
                sel = {"S": _plain(_selectivity(np.array([q1, q2], dtype=float), report["y1"])), "low": None, "high": None}
                band = None
            cell = lambda key, i, j: "" if sel[key] is None or sel[key][i][j] is None else sel[key][i][j]
            edge = lambda k, c, i, j: "" if band is None or band[k][c][i][j] is None else band[k][c][i][j]
            for i, pressure in enumerate(report["P"]):
                for j, y in enumerate(report["y1"]):
                    provenance = {}
                    state_status = "" if status is None else names[status[i][j]]
                    if workflow == "Wilkins_selected":
                        provenance.update(report["wilkins_choice"])
                        provenance.update({field: cells[i][j] for field, cells in report["wilkins_ranges"].items()})

                    rows.append({**self.labels, **provenance, "T_K": report["temperature"], "P_bar_abs": pressure, "y1": y,
                                 "f1_bar": pressure * y, "f2_bar": pressure * (1 - y), "source": source,
                                 "q1_mol_kg": "" if q1[i][j] is None else q1[i][j],
                                 "q2_mol_kg": "" if q2[i][j] is None else q2[i][j],
                                 "q1_low_mol_kg": edge(0, 0, i, j), "q1_high_mol_kg": edge(1, 0, i, j),
                                 "q2_low_mol_kg": edge(0, 1, i, j), "q2_high_mol_kg": edge(1, 1, i, j),
                                 "selectivity": cell("S", i, j), "selectivity_low": cell("low", i, j),
                                 "selectivity_high": cell("high", i, j), "status": state_status})
        return _csv_text(fields, rows)

    def surfaces_csv(self, *, temperature=None, factor=2.0, floor=1.0, nrmse_limit=False, overrides=None,
                     gibbs_check=False):
        """The surfaces of all analyzed workflows in one CSV table, one row for each workflow and grid point.

        ``retained`` is True if the workflow passes screening with these limits. Without ``temperature`` the table has the
        rows of every analyzed temperature.
        """
        self._select(temperature)
        temperatures = sorted(self._analyses) if temperature is None else [temperature]
        fields = ["material", "component_1", "component_2", "T_K", "workflow", "family", "form", "retained",
                  "P_bar_abs", "y1", "f1_bar", "f2_bar", "q1_mol_kg", "q2_mol_kg", "selectivity", "status"]
        names = {OK: "ok", EXTRAPOLATED: "extrapolated", NO_PREDICTION: "outside_pure_range",
                 FAILED: "unavailable", SELECTION_PENDING: "selection_pending"}
        info = {row["workflow"]: row for row in self.catalog()}
        text = lambda v: "" if v is None or not math.isfinite(v) else repr(float(v))
        rows = []
        for value in temperatures:
            a = self._select(value)
            table, _, _ = self._screen(a, float(factor), float(floor), dict(overrides or {}), bool(nrmse_limit),
                                       bool(gibbs_check))
            sel = _selectivity(a["q"], a["y1"])
            for w, workflow in enumerate(a["workflows"]):
                head = {**self.labels, "T_K": a["temperature"], "workflow": workflow,
                        "family": info.get(workflow, {}).get("family", ""), "form": table[w]["form"],
                        "retained": table[w]["retained"]}
                for i, pressure in enumerate(a["P"]):
                    for j, y in enumerate(a["y1"]):
                        rows.append({**head, "P_bar_abs": pressure, "y1": y, "f1_bar": pressure * y,
                                     "f2_bar": pressure * (1 - y), "q1_mol_kg": text(a["q"][0, w, i, j]),
                                     "q2_mol_kg": text(a["q"][1, w, i, j]), "selectivity": text(sel[w, i, j]),
                                     "status": names[int(a["status"][w, i, j])]})
        return _csv_text(fields, rows)

    def parameters_json(self):
        """The fitted parameters of each workflow in this session, as JSON text.

        Each entry is one fit: the workflow, the temperatures of the pure-component data of the two gases, the temperature
        of the binary calibration and the isobar, if any, and the parameters. The parameters are the values that
        the trained workflow keeps, with the names that the implementation uses. A pure-component fit gives its equation
        and its parameter vector: (q, b) for Langmuir, (q_high, b_high, q_low, b_low) for DSL, (q, b, t) for
        Toth, with q in mol/kg and b in 1/bar. For the other workflows, ``module`` names the module whose
        documentation gives the order and the units of the parameters. A long array (a table of data) is given by
        its size only. A fit that failed gives its error.
        """
        info = {row["workflow"]: row for row in self.catalog()}
        fits = []
        for key, model in self._cache.get("trained", {}).items():
            workflow = key[0]
            entry = {"workflow": workflow, "family": info.get(workflow, {}).get("family", ""),
                     "form": info.get(workflow, {}).get("form", ""), "fit": info.get(workflow, {}).get("fit", "")}
            if len(key) == 2:
                entry["mode"] = key[1]
            else:
                _, temps, calibration_t, isobar, input_t = key
                entry.update({"pure_T_K": list(temps) if temps is not None else None,
                              "calibration_T_K": calibration_t, "isobar_bar": isobar, "inputs_T_K": input_t})
            if isinstance(model, (str, Exception)):
                entry["error"] = str(model)
            else:
                # The module whose documentation gives the order and the units of the parameter vectors.
                module = model.__module__ if isinstance(model, types.FunctionType) else type(model).__module__
                entry["module"] = module.rsplit(".", 1)[-1]
                entry["parameters"] = _parameters(model)
            fits.append(entry)
        fits.sort(key=lambda e: (e["workflow"], str(e.get("pure_T_K")), str(e.get("mode"))))
        return json.dumps(_plain({"labels": self.labels, "fits": fits}), indent=1)

    def suggestions_csv(self, suggestions, *, temperature=None):
        """A Binary data table for the points to measure, with empty reference columns to fill in."""
        analysis = self._select(temperature)
        fields = ["material", "component_1", "component_2", "state_id", "T_K", "P_bar_abs", "y1",
                  "f1_bar", "f2_bar", "q1_ref_mol_kg", "q2_ref_mol_kg"]
        rows = [{**self.labels, "state_id": f"binary-{n}", "T_K": analysis["temperature"],
                 "P_bar_abs": s["P"], "y1": s["y1"], "f1_bar": s["P"] * s["y1"], "f2_bar": s["P"] * (1 - s["y1"])}
                for n, s in enumerate(suggestions, 1)]
        return _csv_text(fields, rows)


# ------------------------------------------------------------------ worker bridge

_session = None
_job = None


def _steps(method, args, progress):
    # One bridge call as a step generator. The long methods yield after each prediction row.
    global _session
    if method == "wilkins_guide":
        return select_dsbet(**args)
    if method == "open":
        _session = Session(args["pure_1"], args["pure_2"], states=args.get("states"),
                           calibration=args.get("calibration"), area_ratios=args.get("area_ratios"),
                           site_capacity=args.get("site_capacity"), model_inputs=args.get("model_inputs"),
                           saturation=args.get("saturation"),
                           temperature_fit=args.get("temperature_fit"),
                           reference_temperature=args.get("reference_temperature"),
                           equal_weights=bool(args.get("equal_weights")))
        return {"info": _session.info(), "catalog": _session.catalog(), "converted": _session.converted}
    if method == "composer_options":
        return composer.options()
    if _session is None:
        raise ValueError("Load both pure-component isotherms first")
    if method == "compose":
        return _session.compose(args["rule"], args["pure_1"], args["pure_2"], args["fit"])
    if method == "benchmark":
        return (yield from _session._benchmark_steps(args.get("workflows"), progress))
    if method == "analyze":
        yield from _session._analyze_steps(args["workflows"], args["temperature"], args["pressures"], args["y1"],
                                           stride=int(args.get("stride", 2)), progress=progress)
        return _session.reports(**args.get("screening", {}))
    if method == "report":
        return _session.reports(**args)
    if method == "surface_csv":
        return {"text": _session.surface_csv(args.get("workflow"), temperature=args.get("temperature"),
                                             calibrated=bool(args.get("calibrated")), **args.get("screening", {}))}
    if method == "surfaces_csv":
        screening = {k: v for k, v in args.get("screening", {}).items()
                     if k in ("factor", "floor", "nrmse_limit", "overrides", "gibbs_check")}
        return {"text": _session.surfaces_csv(temperature=args.get("temperature"), **screening)}
    if method == "parameters_json":
        return {"text": _session.parameters_json()}
    if method == "iast_band_csv":
        screening = {k: v for k, v in args.get("screening", {}).items()
                     if k in ("factor", "floor", "nrmse_limit", "overrides", "gibbs_check", "composed_votes")}
        return {"text": _session.iast_band_csv(args.get("workflow"), temperature=args.get("temperature"), **screening)}
    if method == "suggestions_csv":
        return {"text": _session.suggestions_csv(args["suggestions"], temperature=args.get("temperature"))}
    raise ValueError(f"Unknown method {method}")


def call(method, payload="{}", progress=None):
    """JSON bridge for the workbench worker: one session per page, text in and text out.

    An error comes back as {"error": message}, with one line for the page. For an error that is not an input
    error, the traceback also goes to standard error (the browser console).
    """
    try:
        return json.dumps(_drain(_steps(method, json.loads(payload) if payload else {}, progress)))
    except Exception as exc:
        return json.dumps({"error": _report(exc)})


def _report(exc):
    # The message for the page. The traceback of a defect goes to the console.
    if not isinstance(exc, _ERRORS) or isinstance(exc, KeyError):
        traceback.print_exception(exc)
    return _message(exc)


def start(method, payload="{}", progress=None):
    """Begin a bridge call that ``step`` runs in time slices.

    This is for a page that has no worker thread. Between two slices the page can draw the progress.
    """
    global _job
    _job = _steps(method, json.loads(payload) if payload else {}, progress)


def step(budget_ms=50.0):
    """Run the call from ``start`` for about ``budget_ms`` milliseconds.

    Returns JSON text: {"done": false}, or {"done": true, "result": ...} with the result of ``call``.
    One fit is one step, so a slice can be longer than the budget.
    """
    global _job
    if _job is None:
        raise RuntimeError("No call is in progress")
    end = time.perf_counter() + budget_ms / 1000.0
    try:
        while True:
            next(_job)
            if time.perf_counter() >= end:
                return json.dumps({"done": False})
    except StopIteration as stop:
        _job = None
        return json.dumps({"done": True, "result": stop.value})
    except Exception as exc:
        _job = None
        return json.dumps({"done": True, "result": {"error": _report(exc)}})
    except BaseException:
        _job = None
        raise
