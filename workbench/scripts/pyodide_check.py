"""Run each workflow of the workbench catalog through the browser bridge (``mixture_isotherms.web.call``).

The same code runs under CPython and under Pyodide, so that the two results can be compared.
``pyodide-check.mjs`` runs it in Pyodide with the numpy and scipy of the browser. The steps:

    PYTHONPATH=src python workbench/scripts/pyodide_check.py run --out /tmp/cpython.json
    node workbench/scripts/pyodide-check.mjs --pyodide <folder with pyodide.mjs> --out /tmp/pyodide.json
    python workbench/scripts/pyodide_check.py compare /tmp/cpython.json /tmp/pyodide.json --csv /tmp/check.csv

The times in the table are processor times (``time.process_time`` in CPython, ``process.cpuUsage`` of Node for
Pyodide), so that other programs on the computer change them less than the elapsed times.

Each case opens one bundled example, as the page does, and gives it the inputs that some workflows need
(area ratios, a shared site capacity and model-specific parameters). These inputs
only make the code run. They are not data of the example material. Each workflow then runs ``analyze`` on a
3 x 3 grid at the first temperature and ``benchmark`` on the binary states of the example.
"""

import json
import sys
import time

GRID = {"pressures": [0.1, 0.5, 1.0], "y1": [0.1, 0.5, 0.9], "stride": 2}
# Statuses of a prediction row that give loadings.
PREDICTED = ("ok", "extrapolated")


def _zeolite_inputs(material, components, temperature):
    # The parameter forms of examples/special/zeolite_models, with capacities above the loadings of the example.
    return {"material": material, "components": components, "conditions": [
        {"workflow": "Nitta_heterogeneous", "T_K": temperature, "parameters": {
            "site_capacity_mol_kg": 6.0, "site_fractions": [0.67, 0.33], "occupancies": [[1.375, 0], [0, 1.624]],
            "energy_offsets_K": [[0, 0], [0, 326.5]]}},
        {"workflow": "Ruthven_cage", "T_K": temperature, "parameters": {
            "cage_density_mol_kg": 0.45, "molecular_volume_fractions": [0.0769, 0.0741]}},
        {"workflow": "Ustinov_cavity", "T_K": temperature, "parameters": {
            "cage_density_mol_kg": 0.8, "max_occupancy": 24, "free_energy_degree": 2}},
        {"workflow": "MSAM_Jensen", "T_K": temperature, "parameters": {"wall_fraction": 0.65}}]}


# Case ID, example ID, the inputs of the other fields of the page.
CASES = (
    ("synthetic", "synthetic", {"area_ratios": [1.2, 1.0], "site_capacity": 2.0, "zeolite": True}),
    ("calf20", "calf20-co2-n2", {"area_ratios": [1.2, 1.0], "site_capacity": 6.0, "zeolite": True}),
)


def payload(example, extra):
    """The arguments of ``open`` for an example, as the page sends them."""
    files = example["files"]
    args = {"pure_1": files["pure_1"], "pure_2": files["pure_2"], "states": files.get("states"),
            "calibration": files.get("calibration"), "area_ratios": extra.get("area_ratios"),
            "site_capacity": extra.get("site_capacity"), "model_inputs": None,
            "temperature_fit": example.get("temperature_fit") or False, "reference_temperature": None}
    return args


class Checker:
    """One session per case. ``open_case`` returns the catalog; ``run`` checks one workflow."""

    def __init__(self, examples):
        from mixture_isotherms import web

        self.web = web
        self.examples = {e["id"]: e for e in examples}
        self.case = None
        self.temperature = None
        self.has_states = False

    def _call(self, method, args, progress=None):
        return json.loads(self.web.call(method, json.dumps(args), progress))

    def open_case(self, case_id):
        case = next(c for c in CASES if c[0] == case_id)
        _, example_id, extra = case
        args = payload(self.examples[example_id], extra)
        opened = self._call("open", args)
        if "error" in opened:
            raise RuntimeError(f"open {case_id}: {opened['error']}")
        info = opened["info"]
        if extra.get("zeolite"):
            labels = info["labels"]
            args["model_inputs"] = _zeolite_inputs(labels["material"], [labels["component_1"], labels["component_2"]],
                                                   info["temperatures"][0])
            opened = self._call("open", args)
            if "error" in opened:
                raise RuntimeError(f"open {case_id} with model inputs: {opened['error']}")
            info = opened["info"]
        self.case = case_id
        self.temperature = info["temperatures"][0]
        self.has_states = bool(info["n_states"])
        return json.dumps([{"workflow": row["workflow"], "row": row["row"], "missing": row["missing"],
                            "other": row["other"]} for row in opened["catalog"]])

    def run(self, workflow, progress=None):
        """Analyze and score one workflow. Returns JSON text with the times, statuses and numbers."""
        seen = []
        clock = time.perf_counter

        def note(done, total, label):
            seen.append(clock())
            if progress is not None:
                progress(done, total, label)

        out = {"case": self.case, "workflow": workflow, "error": "", "numbers": {}, "status": {}}
        cpu = time.process_time()
        start = clock()
        try:
            analyzed = self._call("analyze", {"workflows": [workflow], "temperature": self.temperature, **GRID,
                                              "screening": {"floor": 1e9}}, note)
            middle = clock()
            scored = self._call("benchmark", {"workflows": [workflow]}) if self.has_states else None
            end = clock()
        except Exception as exc:          # the check records every failure, also the unexpected ones
            out.update(error=f"{type(exc).__name__}: {exc}", t_total=clock() - start)
            return json.dumps(out)
        out.update(t_analyze=middle - start, t_benchmark=end - middle, t_total=end - start, n_progress=len(seen),
                   t_cpu=time.process_time() - cpu,
                   max_gap=max((b - a for a, b in zip([start, *seen], [*seen, middle])), default=middle - start))
        if "error" in analyzed:
            out["error"] = analyzed["error"]
            return json.dumps(out)
        report = analyzed["reports"][0]
        row = report["table"][0]
        out["reasons"] = row["reasons"]
        codes = {0: "ok", 1: "extrapolated", 2: "outside_pure_range", 3: "failed", 4: "selection_pending"}
        status = {}
        for line in report["status"][0]:
            for code in line:
                status[codes.get(code, str(code))] = status.get(codes.get(code, str(code)), 0) + 1
        out["status"]["surface"] = status
        numbers = out["numbers"]
        numbers["q1"] = [v for line in report["q1"][0] for v in line]
        numbers["q2"] = [v for line in report["q2"][0] for v in line]
        numbers["nrmse"] = row["nrmse"]
        numbers["curve"] = [v for gas in report["pure"] for v in gas["curve"][0]]
        if scored is not None:
            if "error" in scored:
                out["error"] = "benchmark: " + scored["error"]
                return json.dumps(out)
            rows = scored["rows"]
            out["status"]["states"] = sorted({r["status"] for r in rows})
            out["detail"] = next((r.get("detail", "") for r in rows if r["status"] not in PREDICTED), "")
            numbers["states"] = [r.get(f"{q}_pred_mol_kg") for r in rows for q in ("q1", "q2")]
        return json.dumps(out)


def run_all(examples, cases=None, workflows=None, log=print):
    """Every case and every workflow. Returns the list of results."""
    checker = Checker(examples)
    results = []
    for case_id, _, _ in CASES:
        if cases and case_id not in cases:
            continue
        catalog = json.loads(checker.open_case(case_id))
        for entry in catalog:
            if workflows and entry["workflow"] not in workflows:
                continue
            if entry["missing"]:
                results.append({"case": case_id, "workflow": entry["workflow"], "skipped": "; ".join(entry["missing"])})
                continue
            result = json.loads(checker.run(entry["workflow"]))
            results.append(result)
            log(f"{case_id} {entry['workflow']}: {result.get('t_total', 0):.2f} s {result['error'][:120]}")
    return results


# Below these magnitudes a difference is absolute: loadings in mol/kg, NRMSE in percent (1 % is the default
# floor of screening).
FLOORS = {"nrmse": 1.0}
FLOOR = 1e-10
TOLERANCE = 1e-8


def _relative(a, b, floor):
    """Largest relative difference of two number lists, and the count of entries that are finite in one only."""
    largest, mismatch = 0.0, 0
    for x, y in zip(a, b):
        if x is None or y is None:
            mismatch += (x is None) != (y is None)
            continue
        largest = max(largest, abs(x - y) / max(abs(x), abs(y), floor))
    return largest, mismatch + abs(len(a) - len(b))


def _case(ref, got):
    """Compare one case of one workflow. Returns (ok, largest difference, mismatches, notes)."""
    if "skipped" in ref:
        return None, 0.0, 0, ["not run: needs " + ref["skipped"]]
    if got is None:
        return False, 0.0, 0, ["no Pyodide result"]
    notes = []
    if got["error"] or ref["error"]:
        if got["error"] != ref["error"]:
            notes.append(f"Pyodide error: {got['error']}" if got["error"] else f"CPython error: {ref['error']}")
        else:
            notes.append(f"error in both: {got['error']}")
    largest, mismatch, parts = 0.0, 0, []
    for name, values in ref.get("numbers", {}).items():
        part, missing = _relative(values, got.get("numbers", {}).get(name, []), FLOORS.get(name, FLOOR))
        largest, mismatch = max(largest, part), mismatch + missing
        if part > TOLERANCE:
            parts.append(f"{name} {part:.1e}")
    if parts:
        notes.append("differences: " + ", ".join(parts))
    if mismatch:
        notes.append(f"{mismatch} values finite in one result only")
    if ref.get("status") != got.get("status"):
        notes.append(f"statuses differ: CPython {ref.get('status')}, Pyodide {got.get('status')}")
    surface = ref.get("status", {}).get("surface", {})
    if not got["error"] and surface and not any(surface.get(s) for s in PREDICTED + ("selection_pending",)):
        notes.append("no prediction on the grid in both: " + "; ".join(ref.get("reasons", []))[:160])
    ok = not got["error"] and ref.get("status") == got.get("status") and not mismatch
    return ok, largest, mismatch, notes


def _seconds(result):
    # The processor time of a result, or the elapsed time of an older result without it.
    return result.get("t_cpu", result.get("t_total", 0.0))


def compare(reference, browser):
    """Rows of the results table: CPython against Pyodide, one row for each workflow, the cases side by side."""
    got = {(r["case"], r["workflow"]): r for r in browser}
    order, by_workflow = [], {}
    for ref in reference:
        if ref["workflow"] not in by_workflow:
            order.append(ref["workflow"])
        by_workflow.setdefault(ref["workflow"], []).append(ref)
    rows = []
    for workflow in order:
        row = {"workflow": workflow, "pyodide_ok": "", "t_pyodide_s": "", "t_cpython_s": "", "max_rel_diff": "",
               "note": "", "max_progress_gap_pyodide_s": ""}
        oks, largest, notes, times, gaps = [], 0.0, [], {"py": 0.0, "c": 0.0}, []
        for ref in by_workflow[workflow]:
            other = got.get((ref["case"], workflow))
            ok, part, _, case_notes = _case(ref, other)
            row[f"t_pyodide_{ref['case']}_s"] = row[f"t_cpython_{ref['case']}_s"] = ""
            if ok is not None:
                oks.append(ok)
                largest = max(largest, part)
                if other is not None:
                    py_time, c_time = _seconds(other), _seconds(ref)
                    times["py"] += py_time
                    times["c"] += c_time
                    row[f"t_pyodide_{ref['case']}_s"] = f"{py_time:.3f}"
                    row[f"t_cpython_{ref['case']}_s"] = f"{c_time:.3f}"
                    if other.get("max_gap") is not None:
                        gaps.append(other["max_gap"])
            if case_notes:
                notes.append(f"{ref['case']}: " + "; ".join(case_notes))
        if oks:
            row.update(pyodide_ok="yes" if all(oks) else "no", t_pyodide_s=f"{times['py']:.3f}",
                       t_cpython_s=f"{times['c']:.3f}", max_rel_diff=f"{largest:.1e}",
                       max_progress_gap_pyodide_s=f"{max(gaps):.2f}" if gaps else "")
        else:
            row["pyodide_ok"] = "not run"
        row["note"] = " | ".join(notes)
        rows.append(row)
    return rows


def main(argv):
    import argparse
    import csv

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run", help="run the check with this Python (CPython)")
    run.add_argument("--out", required=True)
    run.add_argument("--case", action="append")
    run.add_argument("--workflow", action="append")
    both = sub.add_parser("compare", help="compare a CPython result with a Pyodide result")
    both.add_argument("cpython")
    both.add_argument("pyodide")
    both.add_argument("--csv", required=True)
    args = parser.parse_args(argv)
    if args.command == "run":
        from mixture_isotherms.workbench import examples

        results = run_all(examples(), args.case, args.workflow, log=lambda text: print(text, flush=True))
        with open(args.out, "w", encoding="utf-8") as stream:
            json.dump(results, stream)
        return 0
    with open(args.cpython, encoding="utf-8") as stream:
        reference = json.load(stream)
    with open(args.pyodide, encoding="utf-8") as stream:
        browser = json.load(stream)
    rows = compare(reference, browser)
    with open(args.csv, "w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    bad = [r for r in rows if r["pyodide_ok"] == "no"]
    far = [r for r in rows if r["max_rel_diff"] and float(r["max_rel_diff"]) > TOLERANCE]
    print(f"{len(rows)} workflows: {sum(r['pyodide_ok'] == 'yes' for r in rows)} run in Pyodide as in CPython, "
          f"{len(bad)} do not, {sum(r['pyodide_ok'] == 'not run' for r in rows)} not run; "
          f"{len(far)} differ by more than {TOLERANCE:g}")
    for r in bad + far:
        print(f"  {r['workflow']} ({r['max_rel_diff']}): {r['note']}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
