"""Head-to-head validation on the same observations for every compared workflow."""
from collections import Counter
from itertools import islice
from math import isfinite


QUANTITIES = ("q1", "q2", "component_mean", "q_total")
FIELDS = (
    "workflow", "quantity", "in_common_group", "excluded_reason",
    "n_requested_workflows", "n_compared_workflows", "compared_workflows",
    "excluded_workflows", "n_states", "n_workflow_supported",
    "n_workflow_extrapolated", "n_workflow_outside_without_prediction",
    "n_workflow_other_unavailable", "n_common_supported", "n_reference",
    "n_mae", "mae_mol_kg", "mae_rank", "n_mape", "mape_pct", "mape_rank",
)


def _blocks(rows, workflows):
    """Each prediction file contains one row per requested workflow per observation."""
    stream, width = iter(rows), len(workflows)
    while block := tuple(islice(stream, width)):
        if tuple(row["workflow"] for row in block) != workflows:
            raise ValueError("Expected one row per workflow per observation, in requested order")
        first = block[0]
        for row in block[1:]:
            for field in ("state_id", "T_K", "P_bar_abs", "y1", "q1_ref_mol_kg",
                          "q2_ref_mol_kg", "q_total_ref_mol_kg"):
                if row.get(field) != first.get(field):
                    raise ValueError(f"Inconsistent {field} within an evaluation observation")
        yield block


def _present(row, field):
    return row.get(field) is not None and row[field] != ""


def _references(row):
    a, b, total = (_present(row, f"{k}_ref_mol_kg") for k in ("q1", "q2", "q_total"))
    return {k for k, present in zip(QUANTITIES, (a, b, a and b, total)) if present}


def _statistics(row):
    """Yield a separate MAE and APE contribution for each available quantity."""
    components = {}
    for key in ("q1", "q2", "q_total"):
        if not _present(row, f"{key}_ref_mol_kg"):
            continue
        ref, pred = (float(row[f"{key}_{v}_mol_kg"]) for v in ("ref", "pred"))
        if not (isfinite(ref) and isfinite(pred)) or ref < 0 or pred < 0:
            raise ValueError(f"{key}: supported row requires finite nonnegative reference and prediction")
        error = abs(pred - ref)
        pct = 100 * error / ref if ref > 0 else None
        yield key, error, pct
        if key != "q_total":
            components[key] = error, pct
    if len(components) == 2:
        (a, pa), (b, pb) = components["q1"], components["q2"]
        yield "component_mean", .5 * (a + b), (.5 * (pa + pb)
                                                if pa is not None and pb is not None else None)


def common_summary(rows, workflows):
    """Return common-state validation scores from the CLI's ordered prediction rows.

    Supply a re-iterable collection or a zero-argument function that opens a fresh
    iterator. Two sequential reads keep memory independent of the number of states.
    A workflow enters the comparison if it has at least one supported state with
    any reference. All such workflows must support a state for it to be scored.
    Only equal-weight component-mean errors receive ranks. A total uptake can be
    measured independently and may conceal equal and opposite component errors.
    """
    workflows = tuple(workflows)
    if not workflows or len(set(workflows)) != len(workflows):
        raise ValueError("Specify one or more distinct workflows")
    if callable(rows):
        open_rows = rows
    else:
        if iter(rows) is rows:
            raise ValueError("For streamed data, pass a function that reopens the predictions")
        open_rows = lambda: iter(rows)

    statuses = {wf: Counter() for wf in workflows}
    ref_counts = Counter()
    members = set()
    n_states = 0
    for block in _blocks(open_rows(), workflows):
        n_states += 1
        refs = _references(block[0])
        ref_counts.update(refs)
        for row in block:
            wf, status = row["workflow"], row["status"]
            statuses[wf][status] += 1
            if refs and status == "ok":
                members.add(wf)
    eligible = tuple(wf for wf in workflows if wf in members)
    excluded = tuple(wf for wf in workflows if wf not in members)
    indices = [i for i, wf in enumerate(workflows) if wf in members]
    common_counts = Counter()
    totals = {wf: Counter() for wf in eligible}
    common = 0
    if eligible:
        for block in _blocks(open_rows(), workflows):
            if not all(block[i]["status"] == "ok" for i in indices):
                continue
            common += 1
            for i in indices:
                wf = workflows[i]
                for quantity, error, pct in _statistics(block[i]):
                    totals[wf][quantity, "abs"] += error
                    if i == indices[0]:
                        common_counts[quantity, "abs"] += 1
                    if pct is not None:
                        totals[wf][quantity, "pct"] += pct
                        if i == indices[0]:
                            common_counts[quantity, "pct"] += 1

    reports = []
    for wf in workflows:
        counts = statuses[wf]
        inside = wf in members
        reason = ""
        if not inside:
            reason = ("no_evaluation_rows" if not counts else
                      "no_supported_reference: " + ", ".join(
                          f"{s}={n}" for s, n in sorted(counts.items())))
        for q in QUANTITIES:
            report = dict(
                workflow=wf, quantity=q, in_common_group=inside, excluded_reason=reason,
                n_requested_workflows=len(workflows), n_compared_workflows=len(eligible),
                compared_workflows=";".join(eligible), excluded_workflows=";".join(excluded),
                n_states=n_states, n_workflow_supported=counts["ok"],
                n_workflow_extrapolated=counts["extrapolated"],
                n_workflow_outside_without_prediction=counts["outside_pure_range"],
                n_workflow_other_unavailable=n_states-counts["ok"]-counts["extrapolated"]-counts["outside_pure_range"],
                n_common_supported=common, n_reference=ref_counts[q],
                mae_rank="", mape_rank="",
            )
            for kind, count_field, score_field in (("abs", "n_mae", "mae_mol_kg"),
                                                   ("pct", "n_mape", "mape_pct")):
                n = common_counts[q, kind] if inside else 0
                report[count_field] = n
                report[score_field] = totals[wf][q, kind] / n if n else ""
            reports.append(report)
    if len(eligible) >= 2:
        for score, rank in (("mae_mol_kg", "mae_rank"), ("mape_pct", "mape_rank")):
            scored = [r for r in reports if r["quantity"] == "component_mean" and r[score] != ""]
            for r in scored:
                r[rank] = 1 + sum(other[score] < r[score] for other in scored)
    return FIELDS, reports
