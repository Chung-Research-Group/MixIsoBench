"""Read the paper's frozen predictions without extracting or executing archive contents."""

from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
import math
import re
import tempfile
from zipfile import ZipFile

import numpy as np


SCORES = "source/Figure_3_grid_css/grid_css_scores.csv"
PREDICTIONS = "archived_inputs/mixture-isotherm-models-v97-analysis-data.zip"
PREDICTIONS_SHA = "015c8333917ec581f9054d874e9f13978f182c70d56cfff71f85de8b4a7f0ddf"
MIB = 1024 * 1024
GASES = ("CO2", "CH4")
PLANE_NAME = re.compile(r"grid/planes/(AFG|GIS)-1_T(\d+)K\.npz")


def _member(zipped, name, limit):
    matches = [info for info in zipped.infolist() if info.filename == name]
    if len(matches) != 1:
        raise ValueError(f"expected exactly one archive member {name}")
    info = matches[0]
    if info.file_size > limit:
        raise ValueError(f"archive member exceeds permitted size: {name}")
    return info


def member_bytes(zipped, name, limit):
    with zipped.open(_member(zipped, name, limit)) as stream:
        data = stream.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"archive member exceeds permitted size: {name}")
    return data


@contextmanager
def _prediction_zip(path):
    # Only unpack the expected member into an unnamed temporary file. The
    # authenticated bytes also bound the contents of its nested NPZ/GZIP files.
    with ZipFile(path) as outer, tempfile.TemporaryFile() as saved:
        maximum = 150 * MIB
        digest = hashlib.sha256()
        with outer.open(_member(outer, PREDICTIONS, maximum)) as stream:
            for block in iter(lambda: stream.read(MIB), b""):
                if saved.tell() + len(block) > maximum:
                    raise ValueError("prediction archive exceeds permitted size")
                digest.update(block)
                saved.write(block)
        if digest.hexdigest() != PREDICTIONS_SHA:
            raise ValueError("prediction archive checksum differs from Supplementary Data 1")
        saved.seek(0)
        with ZipFile(saved) as predictions:
            yield predictions


@contextmanager
def _plane(zipped, material, temperature):
    planes = _planes(zipped, material)
    if temperature not in planes:
        raise ValueError(f"no exact temperature node for {material}; available (K): {tuple(sorted(planes))}")
    name = planes[temperature]
    with np.load(io.BytesIO(member_bytes(zipped, name, 4 * MIB)), allow_pickle=False) as data:
        yield data


def _planes(zipped, material):
    planes = {}
    for name in zipped.namelist():
        match = PLANE_NAME.fullmatch(name)
        if match and match[1] == material:
            temperature = int(match[2])
            if temperature in planes:
                raise ValueError(f"duplicate temperature plane for {material} at {temperature} K")
            planes[temperature] = name
    if not planes:
        raise ValueError(f"no authenticated planes for {material}")
    return planes


def _route_order(data, registry):
    routes = list(data["routes"].astype(str))
    if len(routes) != len(registry) or set(routes) != set(registry):
        raise ValueError("prediction workflow identifiers differ from registry")
    return [routes.index(wf) for wf in registry]


def _calibration(pressure, composition):
    def member(values, targets):
        return np.isclose(values[..., None], targets, rtol=1e-12, atol=0).any(axis=-1)
    return member(pressure, [.03, .1, .3, 1., 3.]) & member(composition, [.3, .7])


def _reference_mask(data):
    mask = data["reference_mask"]
    if not np.array_equal(mask, data["frontier"] >= 1e-4):
        raise ValueError("population-boundary mask and stored probability disagree")
    return mask


def _node(nodes, requested, quantity):
    if not math.isfinite(requested):
        raise ValueError(f"non-finite {quantity}")
    indices = np.flatnonzero(np.isclose(nodes, requested, rtol=1e-12, atol=0))
    if len(indices) != 1:
        raise ValueError(f"no exact {quantity} node; available: {', '.join(map(str, nodes))}")
    return indices[0]


def replay(path, registry, material, temperature, pressure, y_co2):
    """Return saved values at a single unmasked node, with campaign scoring flags."""
    with _prediction_zip(path) as zipped, _plane(zipped, material, temperature) as data:
        order = _route_order(data, registry)
        ip = _node(data["pressures"], pressure, "pressure (bar)")
        iy = _node(data["compositions"], y_co2, "CO2 mole fraction")
        if _reference_mask(data)[ip, iy]:
            raise ValueError("node is outside the supported reference (population boundary)")
        p, y = data["pressures"][ip], data["compositions"][iy]
        reference = data["qref"][ip, iy]
        predictions = data["q"][ip, iy]
        status = data["status"][ip, iy]
        in_range = data["in_range"][ip, iy]
        if np.any(status != 0) or not np.all(np.isfinite(predictions)):
            raise ValueError("incomplete saved predictions at requested node")
        calibration = bool(_calibration(p, y))
        rows = []
        for wf, j in zip(registry, order):
            row = {"material": material, "T_K": temperature, "P_bar": p, "y_CO2": y,
                   "workflow": wf, "binary_calibration_state": calibration,
                   "pure_input_in_range": bool(in_range[j])}
            for k, gas in enumerate(GASES):
                row[f"qref_{gas}_molkg"] = reference[k]
                row[f"q_{gas}_molkg"] = predictions[j, k]
                row[f"{gas}_scored"] = bool(not calibration and reference[k] > 0 and
                                             (gas != "CO2" or y >= .01))
            rows.append(row)
    return rows


class _ErrorTotals:
    def __init__(self, n_workflows):
        self.n = 0
        self.absolute = np.zeros(n_workflows)
        self.relative = np.zeros(n_workflows)

    def add(self, reference, predictions):
        if not np.all(np.isfinite(predictions)) or not np.all(np.isfinite(reference)):
            raise ValueError("non-finite loading in scored data")
        if np.any(reference <= 0):
            raise ValueError("non-positive reference in percentage-error denominator")
        errors = np.abs(predictions - reference[:, None])
        self.n += len(reference)
        self.absolute += errors.sum(axis=0)
        self.relative += (errors / reference[:, None]).sum(axis=0)


def _score_grid(zipped, material, registry):
    totals = [_ErrorTotals(len(registry)) for _ in GASES]
    for temperature in sorted(_planes(zipped, material)):
        with _plane(zipped, material, temperature) as data:
            order = _route_order(data, registry)
            p, y = np.meshgrid(data["pressures"], data["compositions"], indexing="ij")
            valid = ~_reference_mask(data) & ~_calibration(p, y)
            if np.any(data["status"][valid] != 0):
                raise ValueError("non-zero prediction status in supported cells")
            ref, q = data["qref"], data["q"]
            for k, gas in enumerate(GASES):
                keep = valid & (ref[..., k] > 0)
                if gas == "CO2":
                    keep &= y >= .01
                totals[k].add(ref[..., k][keep], q[..., k][keep][:, order])
    return totals


def _score_bed(zipped, material, registry):
    def metadata(filename):
        raw = member_bytes(zipped, filename, MIB)
        return [row for row in csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
                if row["material"] == material]
    summary = [row for row in metadata("bed/coverage_by_reason.csv") if row["scope"] == "all"]
    if len(summary) != 1:
        raise ValueError(f"missing or duplicated bed coverage summary for {material}")
    count, designs = (int(summary[0][field]) for field in ("n", "designs"))
    stages = metadata("bed/stage_coverage_exact.csv")
    nodes = {int(row["step"]): int(row["n_total"])//designs for row in stages} if designs > 0 else {}
    if (not nodes or len(nodes) != len(stages) or min(nodes.values()) < 1
            or any(int(row["n_total"]) % designs for row in stages)
            or sum(nodes.values())*designs != count or count * len(registry) * 16 > 256*MIB):
        raise ValueError("invalid or excessive bed coverage in the prediction archive")
    q = np.empty((count, len(registry), 2))
    ref, y = np.empty((count, 2)), np.empty(count)
    names = [[f"{wf}__{gas}" for wf in registry] for gas in GASES]
    member = f"bed/{material}_bed_predictions.csv.gz"
    seen = set()
    with zipped.open(_member(zipped, member, 16 * MIB)) as raw:
        with gzip.open(raw, mode="rt", encoding="utf-8", newline="") as stream:
            for i, row in enumerate(csv.DictReader(stream)):
                if i >= count or row["material"] != material:
                    raise ValueError("unexpected bed observation count or material")
                key = (row["uniq_id"], int(row["step"]), int(row["node"]))
                if not 1 <= key[2] <= nodes.get(key[1], 0) or key in seen:
                    raise ValueError("invalid or duplicate design, step, node")
                seen.add(key)
                if row["eligible"] != "True" or row["positive_weight_stencil_supported"] != "True":
                    raise ValueError("unsupported state encountered in benchmark bed observations")
                y[i] = float(row["y_CO2"])
                for k, gas in enumerate(GASES):
                    ref[i, k] = float(row[f"qMPD_{gas}_molkg"])
                    q[i, :, k] = [float(row[n]) for n in names[k]]
    if len(seen) != count or len({key[0] for key in seen}) != designs:
        raise ValueError("incomplete bed coverage for this material")
    totals = [_ErrorTotals(len(registry)) for _ in GASES]
    for k, gas in enumerate(GASES):
        keep = ref[:, k] > 0
        if gas == "CO2":
            keep &= y >= .01
        totals[k].add(ref[keep, k], q[keep, :, k])
    return totals


def verify(path, registry, scores):
    """Recompute grid and axial-bed masks and scores from the frozen loadings."""
    with _prediction_zip(path) as zipped:
        for material in sorted({material for material, _, _ in scores}):
            for domain, score_fn in (("grid", _score_grid), ("css", _score_bed)):
                for gas, total in zip(GASES, score_fn(zipped, material, registry)):
                    for j, wf in enumerate(registry):
                        row = scores[(material, wf, gas)]
                        if total.n != row[domain + "_n"]:
                            raise ValueError(f"count mismatch: {material}, {gas}, {wf}, {domain}")
                        for metric, val in (("MAE_molkg", total.absolute[j]),
                                            ("MAPE_pct", 100 * total.relative[j])):
                            observed = val / total.n
                            expected = row[f"{domain}_{metric}"]
                            if not math.isclose(observed, expected, rel_tol=1e-12, abs_tol=1e-13):
                                raise ValueError(f"{domain} {metric} mismatch: {material}, {gas}, {wf}")
