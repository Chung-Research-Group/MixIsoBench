"""Rank the v162 benchmark and check its archived predictions without refitting."""

import argparse
import csv
from importlib.resources import files
import io
import math
from pathlib import Path
import sys
from zipfile import BadZipFile, ZipFile

from . import _paper_archive as archive


GASES = ("CO2", "CH4")
MATERIALS = ("AFG", "GIS")
METRICS = {"mae": "MAE_molkg", "mape": "MAPE_pct"}
SCORE_KEYS = ("material", "workflow", "component")
SCORE_FIELDS = ("grid_n", "css_n", "grid_MAE_molkg", "css_MAE_molkg",
                "grid_MAPE_pct", "css_MAPE_pct")


FIXED_EXTENSION = {"IAST_JS", "RAST_DSL_mNRTL"}
SENSITIVITY = {"MREL", "MR_MSL", "AHEL_uniform", "HIAS_binomial", "VSM_aNRTL"}


def workflow_registry(extended=False, sensitivity=False):
    """Return public workflow metadata keyed by the stable paper identifier."""
    resource = files("mixture_isotherms").joinpath("data", "workflows.csv")
    with resource.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if extended or sensitivity:
        resource = files("mixture_isotherms").joinpath("data", "literature_workflows.csv")
        with resource.open(encoding="utf-8", newline="") as handle:
            requested = FIXED_EXTENSION | (SENSITIVITY if sensitivity else set())
            rows.extend(r for r in csv.DictReader(handle) if r["workflow"] in requested)
    return {record["workflow"]: record for record in rows}


def read_scores(path, registry):
    """Load all component scores from Supplementary Data 1 or a compatible CSV."""
    path = Path(path)
    if path.suffix.lower() == ".zip":
        with ZipFile(path) as zipped:
            member = "extension-analysis/grid_css_scores_46.csv" if "IAST_JS" in registry else archive.SCORES
            if "MREL" in registry:
                member = "additional-models/component_scores.csv"
            content = archive.member_bytes(zipped, member, 1024 * 1024)
    else:
        with path.open("rb") as source:
            content = source.read(1024 * 1024 + 1)
        if len(content) > 1024 * 1024:
            raise ValueError("score CSV exceeds 1 MiB")
    reader = csv.DictReader(io.StringIO(content.decode("utf-8-sig")))
    required = {*SCORE_KEYS, *SCORE_FIELDS, "binary_calibration"}
    if not required.issubset(reader.fieldnames or ()):
        raise ValueError("score table is missing required columns")

    records = {}
    for row in reader:
        key = tuple(row[field] for field in SCORE_KEYS)
        material, workflow, gas = key
        if material not in MATERIALS or gas not in GASES or workflow not in registry:
            raise ValueError(f"unexpected material, workflow or gas: {key}")
        if key in records:
            raise ValueError(f"duplicate score: {key}")
        if row["binary_calibration"].lower() != registry[workflow]["binary_calibration"]:
            raise ValueError(f"calibration group differs from registry: {workflow}")
        entry = {}
        for field in SCORE_FIELDS:
            value = int(row[field]) if field.endswith("_n") else float(row[field])
            if not math.isfinite(value) or value < 0 or (field.endswith("_n") and value == 0):
                raise ValueError(f"invalid {field} for {key}")
            entry[field] = value
        records[key] = entry
    expected = len(MATERIALS) * len(registry) * len(GASES)
    if len(records) != expected:
        raise ValueError(f"expected {expected} component records, found {len(records)}")
    for material in MATERIALS:
        for gas in GASES:
            counts = {(r["grid_n"], r["css_n"]) for (m, _, g), r in records.items()
                      if m == material and g == gas}
            if len(counts) != 1:
                raise ValueError(f"unequal workflow sample counts for {material}, {gas}")
    return records


def _ranks(scores):
    """Competition ranks, shared only for exactly equal scores."""
    ranks = {}
    last_score = None
    for position, (workflow, score) in enumerate(sorted(scores.items(), key=lambda kv: kv[1]), 1):
        if score != last_score:
            rank = position
        ranks[workflow] = rank
        last_score = score
    return ranks


def rank_workflows(records, registry, material, grid_metric="mape", bed_metric="mae", group="all"):
    """Return ranks and equally weighted two-component means for one adsorbent."""
    if material not in MATERIALS or group not in {"all", "pure", "binary"}:
        raise ValueError("unknown material or fitting group")
    workflows = [k for k, v in registry.items() if group == "all" or
                 (group == "binary") == (v["binary_calibration"] == "true")]
    grid_field = "grid_" + METRICS[grid_metric]
    bed_field = "css_" + METRICS[bed_metric]
    def means(field):
        return {wf: sum(records[(material, wf, gas)][field] for gas in GASES) / 2.0
                for wf in workflows}
    grid, bed = means(grid_field), means(bed_field)
    grid_ranks, bed_ranks = _ranks(grid), _ranks(bed)
    rows = []
    for wf in sorted(workflows, key=lambda key: grid_ranks[key]):
        row = {"material": material, "workflow": wf,
               "binary_calibration": registry[wf]["binary_calibration"],
               "grid_rank": grid_ranks[wf], "bed_rank": bed_ranks[wf],
               grid_field: grid[wf], bed_field: bed[wf]}
        for gas in GASES:
            r = records[(material, wf, gas)]
            for field in ("grid_n", "css_n", grid_field, bed_field):
                row[f"{gas}_{field}"] = r[field]
        rows.append(row)
    return rows


def _write_csv(rows, path):
    def write(handle):
        writer = csv.DictWriter(handle, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if path is None:
        write(sys.stdout)
    else:
        with Path(path).open("w", encoding="utf-8", newline="") as handle:
            write(handle)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    rank = sub.add_parser("rank", help="rank the 44 saved workflows on the grid and in the bed")
    rank.add_argument("input", type=Path, help="v162 Supplementary Data 1 ZIP or component-score CSV")
    rank.add_argument("--material", choices=MATERIALS, help="default: both")
    rank.add_argument("--extended", action="store_true", help="Use the 46 loading workflows in v164 Supplementary Data 1 or a 46-workflow score CSV")
    rank.add_argument("--include-sensitivity", action="store_true", help="Include the additional pure-input models with complete grid and bed scores in the v165 archive")
    rank.add_argument("--group", choices=("all", "pure", "binary"), default="all")
    rank.add_argument("--grid-metric", choices=METRICS, default="mape")
    rank.add_argument("--bed-metric", choices=METRICS, default="mae")
    rank.add_argument("--output", type=Path, help="CSV; default: stdout")
    replay = sub.add_parser("replay", help="read saved predictions at one exact grid node")
    replay.add_argument("input", type=Path, help="v162 Supplementary Data 1 ZIP")
    replay.add_argument("--material", required=True, choices=MATERIALS)
    replay.add_argument("--temperature", type=float, required=True, metavar="K")
    replay.add_argument("--pressure", type=float, required=True, metavar="BAR")
    replay.add_argument("--y-co2", type=float, required=True)
    replay.add_argument("--output", type=Path, help="CSV; default: stdout")
    verify = sub.add_parser("verify", help="recompute all grid and bed scores and check sample counts")
    verify.add_argument("input", type=Path, help="v162 Supplementary Data 1 ZIP")
    args = parser.parse_args(argv)
    registry = workflow_registry(getattr(args, "extended", False), getattr(args, "include_sensitivity", False))
    try:
        output = getattr(args, "output", None)
        if output is not None and output.resolve() == args.input.resolve():
            raise ValueError("output must differ from the input file")
        if args.command == "rank":
            scores = read_scores(args.input, registry)
            material_set = [args.material] if args.material else MATERIALS
            rows = [row for material in material_set for row in rank_workflows(
                scores, registry, material, args.grid_metric, args.bed_metric, args.group)]
            _write_csv(rows, args.output)
        elif args.command == "replay":
            rows = archive.replay(args.input, registry, args.material, args.temperature,
                                  args.pressure, args.y_co2)
            _write_csv(rows, args.output)
        else:
            scores = read_scores(args.input, registry)
            archive.verify(args.input, registry, scores)
            print(f"Verified counts, MAE and MAPE for {len(scores)} component records.")
    except (OSError, BadZipFile, ValueError, KeyError) as exc:
        parser.exit(2, f"benchmark: {exc}\n")
    return 0


if __name__ == "__main__":
    main()
