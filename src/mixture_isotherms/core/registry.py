"""Stable numbered workflows in the MixIsoBench catalogue and paper score archives."""

import csv
from importlib.resources import files

# The families in the order of the earliest registered model (origin_year of the registry). A tie in a year is
# broken by the month: the adsorbed solution theory (January 1965) is before the equal-loading correlation of
# Cook and Basmadjian (April 1965).
FAMILIES = (
    "Langmuir-type forms",
    "Multilayer forms",
    "Adsorbed solution theories",
    "Equal-loading correlations",
    "Lattice and exchange models",
    "Size-corrected explicit forms",
    "Surface equations of state",
    "Thermodynamic Langmuir models",
)

# A family is the framework that builds the mixture equilibrium. Three attributes describe physical effects that
# occur in more than one family. Each workflow has one value for each attribute.
ATTRIBUTES = {
    # The model of non-ideal mixing in the adsorbed phase.
    "nonideality": ("none", "Wilson", "Flory-Huggins", "NRTL", "aNRTL", "mNRTL", "UNIQUAC", "van Laar", "ABC", "SPD",
                    "virial", "mean-field", "Margules", "osmotic", "regular solution"),
    # An explicit description of a non-uniform surface in the mixture calculation. A pure-component isotherm with an
    # exponent (Sips, Toth) or with two terms as the input of a solution theory does not count.
    "heterogeneity": ("none", "two-site", "regions", "energy distribution", "site types"),
    # An explicit term or input for unequal molecular sizes or saturation capacities. The Flory-Huggins and
    # UNIQUAC activity coefficient models also have size terms; these are in "nonideality".
    "size_effect": ("none", "capacity correction", "regions", "multisite", "area ratio", "cage free volume", "covolume"),
}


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
    for row in rows:
        if row["model_family"] not in FAMILIES:
            raise ValueError(f"{row['workflow']}: unknown model family {row['model_family']!r}")
        for name, values in ATTRIBUTES.items():
            if row.get(name) not in values:
                raise ValueError(f"{row['workflow']}: {name} must be one of {', '.join(values)}")
    return registry
