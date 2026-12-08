"""Write the model index of README.md and the file docs/workflows.md from src/mixture_isotherms/data/workflows.csv."""

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "src/mixture_isotherms/data/workflows.csv"
README = ROOT / "README.md"
GUIDE = ROOT / "docs/workflows.md"
FAMILY_FIGURE_ALT = (
    "Eight approaches to mixture adsorption, in the order of the earliest model of the library: competition for "
    "sites (1931), successive layers (1946), adsorbed solutions (1965), pure-component pressures at equal loading "
    "(1965), lattice occupancy (1973), unequal molecular areas (1981), a mobile two-dimensional fluid "
    "(1986) and local composition (2022)."
)

# Separate variants within a model when a different paper supplied the equation.
DISPLAY = {
    "RAST_DSL": "Real adsorbed solution theory (RAST), damped Wilson",
    "RAST_T": "Real adsorbed solution theory (RAST), damped Wilson",
    "RAST_T_generalized": "Real adsorbed solution theory (RAST), damped Wilson",
    "RAST_DSL_mNRTL": "RAST (modified NRTL)",
    "RAST_DSL_SPD": "RAST (Talu SPD)",
    "RAST_DSL_ABC": "RAST (symmetric Margules with damping, ABC)",
    "RAST_DSL_Margules3": "RAST (asymmetric Margules with damping)",
    "RAST_DSL_Margules3_capacity": "RAST (asymmetric Margules with damping)",
    "RAST_DSL_Margules1_const": "RAST (symmetric Margules without damping)",
    "RAST_DSL_Margules3_const": "RAST (asymmetric Margules without damping)",
    "RAST_T_Sochard_NRTL": "RAST (ordinary NRTL)",
    "RAST_T_Sochard_UNIQUAC": "RAST (UNIQUAC)",
    "RAST_DSL_vanLaar": "RAST (damped van Laar)",
    "RAST_DSL_SPD_aNRTL": "RAST (spreading-pressure-dependent aNRTL)",
    "dsEL_geometric": "Size-corrected extended Langmuir (geometric mean)",
    "AHEL_uniform": "Heterogeneous extended Langmuir (AHEL, uniform energies)",
    "MREL": "Multiregion extended Langmuir (MREL)",
    "MR_MSL": "Multiregion multisite Langmuir (MR-MSL)",
    "CAMT_GM": "Co-adsorption mean-field theory (CAMT)",
    "CAMT_AM": "Co-adsorption mean-field theory (CAMT)",
    "HIAS_binomial": "Heterogeneous ideal adsorbed solution (HIAS)",
    "VSM_aNRTL": "Vacancy solution with adsorption NRTL (VSM–aNRTL)",
}

# For each family: the framework that builds the mixture equilibrium, and examples for the README.
# The families in the order of registry.FAMILIES: the order of the earliest model of the library.
FAMILY_NOTES = {
    "Langmuir-type forms": ("an explicit equation for competition on sites",
                           "Extended Langmuir, competitive Toth, dual-site Langmuir"),
    "Multilayer forms": ("successive layers",
                        "Extended BET, generalized BET, extended Hüttig"),
    "Adsorbed solution theories": ("pure reference states at the spreading pressure of the mixture",
                                  "IAST, explicit IAST, RAST, segregated IAST"),
    "Equal-loading correlations": ("pure gas pressures at equal loading",
                                  "Cook–Basmadjian, Kidnay–Myers, Masukawa–Kobayashi"),
    "Lattice and exchange models": ("a lattice or a solution with vacancies",
                                   "Vacancy solution theory, multisite Langmuir, statistical cage models"),
    "Size-corrected explicit forms": ("an explicit equation with a correction for unequal capacities",
                                     "LeVan–Vermeulen, segregated explicit isotherm"),
    "Surface equations of state": ("an equation of state for a mobile two-dimensional adsorbed phase",
                                  "Two-dimensional van der Waals, ZGR, PR; scaled-particle hard discs"),
    "Thermodynamic Langmuir models": ("a Langmuir equilibrium with activity coefficients for the adsorbates and the vacant sites",
                                     "Generalized Langmuir"),
}

# The rule for the families and the meaning of the three attribute columns of the library.
CLASSIFICATION = """A family is the framework that builds the mixture equilibrium: {frameworks}. A variant stays in the family of its parent equation. Three physical effects occur in more than one family. The library gives them as attributes; see [Attributes across families](#attributes-across-families)."""

ATTRIBUTE_LABELS = {"nonideality": "nonideal mixing", "heterogeneity": "energetic heterogeneity", "size_effect": "a size effect"}
ATTRIBUTE_NOTES = {
    "nonideality": "The model of nonideal mixing in the adsorbed phase. Wilson, the NRTL forms and UNIQUAC are local-composition models.",
    "heterogeneity": "An explicit description of energetic heterogeneity (sites of different adsorption energy) in the mixture calculation. A pure-component isotherm with an exponent (Sips, Toth) or with two terms as the input of a solution theory does not count.",
    "size_effect": "An explicit term or input for unequal molecular sizes or saturation capacities. The Flory–Huggins and UNIQUAC activity coefficient models also have size terms; these are in `nonideality`.",
}
ATTRIBUTE_FIGURE_ALT = ("Three physical effects that occur in several families: nonideal mixing in the adsorbed phase, energetic heterogeneity and a size effect. The middle panel counts the models with each effect in each family, and the right panel counts the models in each combination of the three.")
WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten"}

NOTES = """## Reading the provenance

- **Gas-mixture equations and pure-component inputs.** Markham and Benton give the gas-mixture Langmuir form. [Langmuir (1918)](https://doi.org/10.1021/ja02242a004) describes a pure gas. IAST uses the same Myers–Prausnitz mixture model with different inputs, including [Sips (1948)](https://doi.org/10.1063/1.1746922), [Tóth (1971)](https://cir.nii.ac.jp/crid/1573387449959730304), [Jensen–Seaton (1996)](https://doi.org/10.1021/la9509460) and [thermodynamic Langmuir (2020)](https://doi.org/10.1007/s10450-019-00185-4). The fit labelled `T_generalized` widens the allowed Tóth exponent.
- **Sites and layers.** Mathias et al. give an early binary dual-site Langmuir treatment. [Ritter et al. (2011)](https://doi.org/10.1021/la104965w) compare site assignments. PP (perfect positive correlation of the site energies; IDs ending in `_aligned`) pairs the two stronger terms, and PN (perfect negative correlation; IDs ending in `_crossed`) pairs a stronger term with a weaker one. Gritti and Guiochon derived the competitive single-site BET form for liquid adsorption; [Wilkins et al. (2025)](https://doi.org/10.1021/acs.iecr.5c02627) give its gas-pressure form and dual-site extension.
- **Activity coefficient models.** The damped Wilson, modified NRTL and Talu SPD rows name the specific RAST formulations. [Yancey et al. (2022)](https://doi.org/10.1021/acs.langmuir.2c01491) used DSL inputs for these three and Jensen–Seaton inputs for IAST. SPD predicts adsorbed mole fractions on one calibrated isobar. For AST–aNRTL, [Kaur et al. (2019)](https://doi.org/10.1007/s10450-019-00127-0) give the activity coefficient model and Tun and Chen give the prediction from pure-component data that is used here.
- **Control.** `IAST_tabulated` interpolates measured or simulated pure-component loadings and uses the [IAST mixture model (1965)](https://doi.org/10.1002/aic.690110125). Select it separately. [Interpolation implementation, Simon et al. (2016)](https://doi.org/10.1016/j.cpc.2015.11.016)

## Using the workflows

The [century review](literature/century.md) gives the data required by each new workflow, worked examples and the models that require separate measurements.

RAST–Margules has five workflows. The [equations and selection table](models/rast-margules.md) distinguish symmetric and asymmetric composition dependence, and fitted, capacity-derived or absent spreading-pressure damping.

Sochard's NRTL and UNIQUAC fits use ordinary, composition-dependent activities and separate binary adsorption data. UNIQUAC requires dimensionless molecular volume and surface parameters in component order (`--uniquac-volume R1 R2 --uniquac-surface Q1 Q2`). These equations may retain nonideal activity coefficients at vanishing total loading. [Sochard et al.](https://doi.org/10.1002/aic.12220)

The extended BET workflows (`BET_free`, `BET_common` and the five `DBET_*` workflows) fit the multilayer constant ℓ of each gas by default. The BET terms of a gas diverge at the fugacity 1/ℓ. For a vapor with a known saturation fugacity, supply `--saturation-fugacity` with a CSV of `T_K`, `component` (the name in the pure-component file, or 1 or 2) and `f_sat_bar`. These workflows then hold ℓ = 1/f<sub>sat</sub> for that gas and temperature and fit only the other parameters. Well below the critical point, f<sub>sat</sub> is close to the vapor pressure. A gas or temperature without a row keeps the fitted ℓ. The saturation fugacity must exceed the largest pure-component fugacity of the gas. In `DBET_common_EES` the second gas has no multilayer term, so only the value of the first gas applies. The option cannot be combined with `--temperature-fit heat`.

```
T_K,component,f_sat_bar
298.15,water,0.0317
```

For generalized BET supply `--gbet-input` with the temperature-specific first-layer parameters and dew points at the evaluated gas compositions. For `RAST_DSL_SPD_aNRTL` supply the independent reference vacancy capacity using `--vacancy-capacity` (mol/kg). ABC and damped van Laar use binary calibration at the evaluation temperature. [Literature survey](literature/README.md)

Supply two pure-component isotherms at one temperature, component fugacities in bar and absolute loadings in mol/kg. RAST and calibrated generalized Langmuir also need separate binary data. Both generalized Langmuir variants require molecular area ratios, and CAMT needs the shared site capacity. The [workflow table](../src/mixture_isotherms/data/workflows.csv) lists inputs, calibration, fitting choices and sources by ID.

Use `mixisobench workflows --format grouped` to browse the families or `mixisobench predict --workflow all` to select all numbered workflows. [Examples](../examples/synthetic/README.md) · [Saved paper benchmarks](guides/paper-benchmark.md)

## Model notes

For dual-site BET, [workflow 67](models/wilkins.md) fits the pure-component isotherms and calculates component loadings for the selected or eligible site assignments. Automatic pure-component fit selection and binary calibration are available.

For the physical inputs to the heterogeneous Nitta and Ruthven cage models, see [heterogeneous sites and zeolite cages](models/zeolite-models.md). For the Jensen multispace and Ustinov cavity workflows, see [multispace adsorption and cavity filling](models/multispace-and-cavity.md).

Equations, inputs and the check against the source for these models: [site and occupancy fits](models/site-models.md) · [multiregion Langmuir](models/multiregion.md) · [heterogeneous surfaces](models/heterogeneous-surfaces.md) · [CAMT and VSM–aNRTL](models/camt-vsm-anrtl.md) · [generalized BET](models/gbet.md) · [composition-dependent RAST](models/sochard.md) · [virial excess mixing coefficients](models/vemc.md) · [two-dimensional equations of state](models/surface-eos.md) · [workflows from the second literature search](models/literature-workflows.md)
"""


# Publication months of the first models that share a year with another first model. Ties in a year are broken
# by the month: Myers and Prausnitz (January 1965) before Cook and Basmadjian (April 1965); Ruthven, Loughlin
# and Holborow (March 1973) before Lee (December 1973). Sources: the issue dates of the journals (Crossref).
FIRST_MONTH = {
    "https://doi.org/10.1002/aic.690110125": 1,
    "https://doi.org/10.1002/cjce.5450430208": 4,
    "https://doi.org/10.1016/0009-2509(77)80004-3": 3,
    "https://doi.org/10.1002/cjce.5450510611": 12,
}


def short_authors(authors):
    """'A, B & C' -> 'A et al.'; one or two authors stay as they are."""
    return authors.split(",")[0] + " et al." if "," in authors else authors


def render():
    with REGISTRY.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    lane_models = defaultdict(dict)
    for row in rows:
        name = DISPLAY.get(row["workflow"], row["model_form"])
        group = (name, row["origin_authors"], row["origin_year"], row["origin_url"])
        lane_models[row["model_family"]].setdefault(group, []).append(row)

    missing = set(lane_models) ^ set(FAMILY_NOTES)
    if missing:
        raise SystemExit(f"FAMILY_NOTES does not match the families of the registry: {sorted(missing)}")
    # The families in the order of the library: the order of the earliest model of the library.
    lane_models = {lane: lane_models[lane] for lane in FAMILY_NOTES}
    first = {lane: min((int(g[2]), FIRST_MONTH.get(g[3], 13), short_authors(g[1])) for g in groups)[::2]
             for lane, groups in lane_models.items()}
    index = [f"![{FAMILY_FIGURE_ALT}](docs/assets/model-families.svg)", "",
             "| Family | First model | Mixture equilibrium from | Models | Workflows | Examples |",
             "| --- | --- | --- | ---: | ---: | --- |"]
    n_models = sum(len(groups) for groups in lane_models.values())
    frameworks = [FAMILY_NOTES[lane][0] for lane in lane_models]
    classification = CLASSIFICATION.format(frameworks=", ".join(frameworks[:-1]) + ", or " + frameworks[-1])
    guide = ["# Binary adsorption models", "",
             f"{len(rows)} workflows for {n_models} models in {WORDS.get(len(lane_models), len(lane_models))} families. The source column identifies the paper for the mixture equation or named variant. IDs sharing an equation can use different pure-component fits, site assignments or parameter constraints.", "",
             classification, "",
             f"![{FAMILY_FIGURE_ALT}](assets/model-families.svg)", ""]
    for lane, groups in lane_models.items():
        anchor = lane.lower().replace(" ", "-")
        guide.extend([f"## {lane}", "", "| Model | Formulation source | Workflow IDs |",
                      "| --- | --- | --- |"])
        count = 0
        for name, authors, year, url in sorted(groups, key=lambda g: (g[2], g[0])):
            members = groups[(name, authors, year, url)]
            ids = ", ".join(f"`{r['workflow']}`" for r in members)
            guide.append(f"| {name} | [{authors} ({year})]({url}) | {ids} |")
            count += len(members)
        framework, examples = FAMILY_NOTES[lane]
        year, authors = first[lane]
        index.append(f"| [{lane}](docs/workflows.md#{anchor}) | {authors} ({year}) | {framework[0].upper()}{framework[1:]} | {len(groups)} | {count} | {examples} |")
        guide.append("")
    # The attributes: for each value other than "none", the workflows that have it.
    guide.extend(["## Attributes across families", "", f"![{ATTRIBUTE_FIGURE_ALT}](assets/model-attributes.svg)", ""])
    for name, note in ATTRIBUTE_NOTES.items():
        values = defaultdict(list)
        for row in rows:
            if row[name] != "none":
                values[row[name]].append(row)
        guide.extend([f"**`{name}`.** {note}", "", "| Value | Families | Workflow IDs |", "| --- | --- | --- |"])
        for value, members in values.items():
            families = ", ".join(dict.fromkeys(r["model_family"] for r in members))
            guide.append(f"| {value} | {families} | {', '.join('`' + r['workflow'] + '`' for r in members)} |")
        guide.append("")
    # One line in the README for the attributes, with the number of workflows that have each.
    shared = [(label, sum(row[name] != "none" for row in rows)) for name, label in ATTRIBUTE_LABELS.items()]
    index.extend(["", f"Three physical effects occur in more than one family: {shared[0][0]} ({shared[0][1]} workflows), "
                      f"{shared[1][0]} ({shared[1][1]}) and {shared[2][0]} ({shared[2][1]}). "
                      "[Attributes](docs/workflows.md#attributes-across-families)", "", f"![{ATTRIBUTE_FIGURE_ALT}](docs/assets/model-attributes.svg)"])
    readme = README.read_text(encoding="utf-8")
    start = "<!-- model-index:start -->"
    end = "<!-- model-index:end -->"
    prefix, tail = readme.split(start)
    _, suffix = tail.split(end)
    # The sentence above the index has the same counts as the index.
    counts = f"**{len(rows)} workflows for {n_models} models in {WORDS.get(len(lane_models), len(lane_models))} families**"
    prefix, found = re.subn(r"\*\*\d+ workflows [^*]*? families\*\*", counts, prefix)
    if found != 1:
        raise SystemExit("README.md: the sentence with the workflow counts was not found")
    return {
        README: prefix + start + "\n" + "\n".join(index) + "\n" + end + suffix,
        GUIDE: "\n".join(guide) + "\n" + NOTES,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail if either index is stale")
    args = parser.parse_args()
    for path, content in render().items():
        if args.check:
            if path.read_text(encoding="utf-8") != content:
                parser.exit(1, f"Regenerate {path.name} with {Path(__file__).name}\n")
        else:
            path.write_text(content, encoding="utf-8", newline="\n")
