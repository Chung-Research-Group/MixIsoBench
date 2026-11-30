"""Stable numbered workflows in the MixIsoBench catalogue and paper score archives."""

import csv
from importlib.resources import files

FAMILIES = (
    "Langmuir-type forms",
    "Size-corrected explicit forms",
    "Lattice and exchange models",
    "Multilayer forms",
    "Adsorbed solution theories",
    "Local-composition models",
)


def numbered_workflows():
    """Read the unified CSV in permanent workflow-number order."""
    path = files("mixture_isotherms").joinpath("data", "workflows.csv")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [r["row"] for r in rows] != [str(i) for i in range(1, len(rows) + 1)]:
        raise ValueError("Workflow numbers must start at 1 and appear in order")
    registry = {r["workflow"]: r for r in rows}
    if len(registry) != len(rows):
        raise ValueError("Duplicate workflow identifier in the registry")
    return registry
