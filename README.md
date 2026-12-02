<h1><img src="docs/assets/mixisobench-logo.png" alt="MixIsoBench" width="430"></h1>

MixIsoBench predicts binary gas adsorption from the pure isotherms of the two gases. It fits a catalogue of mixture models to your pure data. It then calculates the loading of each gas at the temperatures, pressures and gas compositions that you specify. A model can have more than one workflow, with different pure fits, site assignments or parameter constraints. A screen tests the thermodynamic consistency of each workflow: the pure-component limits, the stability (no negative eigenvalue of the response matrix) and the symmetry of the response matrix (the Gibbs adsorption equation). [Thermodynamic consistency of mixture models](docs/guides/thermodynamic-consistency.md) explains the tests. Add independent mixture measurements or simulation results to see which models predict each component accurately over your operating range. MixIsoBench is for researchers and engineers who need binary loadings on an adsorbent and have few or no binary measurements.

## Install

MixIsoBench needs Python 3.10 or later. Clone the repository and install the package:

```sh
git clone https://github.com/Chung-Research-Group/MixIsoBench.git
cd MixIsoBench
python -m pip install .
```

The installation adds the command `mixisobench`. To run the tests, install with `python -m pip install ".[test]"` and run `python -m pytest`.

## Quick start

Use the workbench in your browser, the command line tool `mixisobench` or the Python package `mixture_isotherms`. All three use the same workflows and the same fits.

### Workbench

```sh
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it. The page runs this package in the browser, so your data stay on your computer. Load two pure isotherms, select the workflows and select **Run**. The page draws the loading surfaces and screens each workflow for thermodynamic consistency (pure-component limits, stability and symmetry of the response matrix). It also shows where the model forms disagree and ranks the workflows against binary reference loadings. [Workbench guide](docs/guides/workbench.md) · [Thermodynamic consistency](docs/guides/thermodynamic-consistency.md)

### Command line

Run this command from the repository root. It predicts the synthetic CO₂/CH₄ example with three workflows:

```sh
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv \
  --states examples/synthetic/validation.csv \
  --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed \
  --output predictions.csv --comparison comparison.csv
```

`predictions.csv` gives the loading of each gas for each workflow and state. `comparison.csv` gives the MAE and MAPE of each workflow, with ranks, on the reference loadings that all the compared workflows support.

### Python

```python
from pathlib import Path

import numpy as np
from mixture_isotherms.web import Session

example = Path("examples/synthetic")
session = Session((example / "pure_1.csv").read_text(), (example / "pure_2.csv").read_text())
session.analyze(["IAST_DSL", "DSL_free_aligned", "VST_Wilson_shared"], 300.0,
                pressures=np.geomspace(0.05, 5.0, 9), y1=np.linspace(0.1, 0.9, 9))
report = session.report()
print(report["representative"], report["spread_summary"])
```

`analyze` fits the workflows and calculates the loadings on a grid of pressures and compositions. `report` screens the workflows and gives the consensus. The representative is the admitted workflow nearest to the consensus surface. [Use the driver from Python](docs/guides/workbench.md#use-the-driver-from-python)

## What MixIsoBench gives

- **Registry of workflows.** One CSV lists the inputs, calibration, fitting choices and sources of each workflow by ID. [Model catalogue](#model-catalogue) · [Workflow CSV](src/mixture_isotherms/data/workflows.csv)
- **Screen with the stability and symmetry tests.** The screen removes the workflows that fail at a grid state or have a negative eigenvalue of the response matrix. It gives the result of the symmetry test for each workflow. The second screen also removes the workflows that fail the symmetry test.
- **Consensus and band.** The consensus is the median over the model forms of the admitted workflows. Each model form has one vote. The band is the 16th to 84th percentile of the form medians. The workbench lists the states with the largest spread as states to measure. [Views](docs/guides/workbench.md#views)
- **Calibrated consensus.** A small number of measured binary states give a weight to each admitted workflow. The calibrated consensus is the weighted geometric mean of the workflows. [Calibrated consensus](docs/guides/calibrated-consensus.md)
- **Ranking against binary data.** The ranking compares the workflows on the binary states that all compared workflows support. It gives the MAE and MAPE of each gas and of the total loading.
- **Composer.** The composer makes a workflow from a mixture rule, a pure isotherm for each gas and a fit. In the workbench, use **Compose a workflow**. [Composed workflows](docs/guides/composer.md)
- **Temperature fit.** The temperature fit gives the pure fit a temperature term. It needs pure isotherms at two temperatures or more. A workflow with a temperature term also predicts at a temperature without pure data. `mixisobench heat` writes the heat of adsorption of each gas. [Temperature fit](docs/guides/workbench.md#temperature-fit)

The screen and the two consensus surfaces are in the workbench and in Python. The registry, the ranking, the composed workflows and the temperature fit are also on the command line.

## Use your own data

Supply two pure isotherms (`T_K`, `f_bar`, `q_mol_kg`) and a table of states (`T_K`, `P_bar_abs`, `y1`, optional reference loadings). Fugacity and pressure are in bar. Loading is absolute uptake in mol/kg. [Input files and units](examples/synthetic/README.md) · [AIF input files](docs/guides/workbench.md#aif-files)

| To | Do this on the command line |
| --- | --- |
| Select all numbered workflows | Use `--workflow all`. |
| List the catalogue | Run `mixisobench workflows --format grouped`. |
| Calibrate the models that need binary data | Use `--calibration` with independent binary states that give both component loadings. |
| Compare models without binary data | Compare the predictions. The column `outside_pure_range` shows extrapolation. See [select a workflow without binary data](docs/guides/workbench.md#select-a-workflow-without-binary-data). |
| Fit a temperature term or the heat of adsorption | Supply pure isotherms at two temperatures or more. Use `--temperature-fit heat` or `mixisobench heat`. |
| Use a composed workflow | Give a composed ID, for example `--workflow C-IAST-DSL-L-free`. |

## Model catalogue

The catalogue contains **114 workflows for 64 models in eight families**. Each workflow specifies its pure inputs, mixing rule and any independent measurements it requires. [Workflows and original papers](docs/workflows.md)

<!-- model-index:start -->
![Eight approaches to mixture adsorption, in the order of the first registered model: competition for sites (1931), adsorbed solutions (1965), pure-gas pressures at equal uptake (1965), lattice occupancy (1973), successive layers (1978), unequal molecular footprints (1981), a mobile two-dimensional fluid (1986) and local composition (2022).](docs/assets/model-families.svg)

| Family | First model | Mixture equilibrium from | Models | Workflows | Examples |
| --- | --- | --- | ---: | ---: | --- |
| [Langmuir-type forms](docs/workflows.md#langmuir-type-forms) | Markham & Benton (1931) | An explicit equation for competition on sites | 11 | 21 | Extended Langmuir, competitive Toth, dual-site Langmuir |
| [Adsorbed solution theories](docs/workflows.md#adsorbed-solution-theories) | Myers & Prausnitz (1965) | Pure reference states at the spreading pressure of the mixture | 21 | 43 | IAST, explicit IAST, RAST, segregated IAST |
| [Equal-loading correlations](docs/workflows.md#equal-loading-correlations) | Cook & Basmadjian (1965) | Pure gas pressures at equal uptake | 3 | 3 | Cook–Basmadjian, Kidnay–Myers, Masukawa–Kobayashi |
| [Lattice and exchange models](docs/workflows.md#lattice-and-exchange-models) | Ruthven et al. (1973) | A lattice or a solution with vacancies | 13 | 16 | Vacancy solution theory, multisite Langmuir, statistical cage models |
| [Multilayer forms](docs/workflows.md#multilayer-forms) | Jaroniec (1978) | Successive layers | 7 | 14 | Extended BET, generalized BET, extended Hüttig |
| [Size-corrected explicit forms](docs/workflows.md#size-corrected-explicit-forms) | LeVan & Vermeulen (1981) | An explicit equation with a correction for unequal capacities | 4 | 7 | LeVan–Vermeulen, segregated explicit isotherm |
| [Surface equations of state](docs/workflows.md#surface-equations-of-state) | Nakahara (1986) | An equation of state for a mobile two-dimensional adsorbed phase | 4 | 8 | Two-dimensional van der Waals, ZGR, PR; scaled-particle hard discs |
| [Thermodynamic Langmuir models](docs/workflows.md#thermodynamic-langmuir-models) | Hamid et al. (2022) | A Langmuir equilibrium with activity coefficients for the adsorbates and the vacant sites | 1 | 2 | Generalized Langmuir |

Three ingredients occur in more than one family: non-ideal mixing (37 workflows), surface heterogeneity (31) and a size effect (26). [Attributes](docs/workflows.md#attributes-across-families)

![Three ingredients that occur in several families: non-ideal mixing in the adsorbed phase, surface heterogeneity and a size effect. The middle panel counts the models with each ingredient in each family, and the right panel counts the models in each combination of the three.](docs/assets/model-attributes.svg)
<!-- model-index:end -->

## Examples

The standard examples use two pure isotherms and a table of states.

| Example | System | Use it to |
| --- | --- | --- |
| [Synthetic](examples/synthetic/README.md) | CO₂/CH₄, synthetic two-site Langmuir data, 300 K | Learn the input files, binary calibration and the scores |
| [CALF-20](examples/calf20_co2_n2/README.md) | CO₂/N₂ on structured CALF-20, measured (Nguyen et al., 2022) | Test the workflows on measured pure isotherms and binary loadings |

The special cases need more inputs or a separate calculator. The [examples index](examples/README.md) lists all examples and links to the README of each folder. Each folder README gives the files and the commands.

[Generalized BET](examples/special/gbet_anatase) · [Grant–Manes](examples/special/grant_manes) · [Wilkins F-200](examples/special/wilkins_f200) · [Zeolite models](examples/special/zeolite_models) · [Prehydrated 13X](examples/special/prehydrated_13x) · [Wet carbon](examples/special/wet_carbon) · [Multispace adsorption](examples/special/msam/) · [Zeolite cavity filling](docs/models/multispace-and-cavity.md#ordered-filling-in-a-zeolite-cage) · [Flexible-framework OFAST](examples/special/ofast/)

## Repository map

```text
MixIsoBench/
├── src/mixture_isotherms/        Python package
│   ├── cli.py                    Command line tool mixisobench
│   ├── web.py                    Driver of the workbench, also for Python scripts
│   ├── workbench.py              Writes the workbench page (mixisobench app)
│   ├── core/                     Pure fits, IAST, temperature and heat fits, composer, input files, registry, ranking
│   ├── langmuir/                 Langmuir-type forms
│   ├── adsorbed_solution/        Adsorbed solution theories
│   ├── equal_loading/            Equal-loading correlations
│   ├── lattice/                  Lattice and exchange models
│   ├── multilayer/               Multilayer forms
│   ├── size_corrected/           Size-corrected explicit forms (the code is in langmuir/cohort.py)
│   ├── surface_eos/              Surface equations of state
│   ├── thermodynamic_langmuir/   Thermodynamic Langmuir models
│   ├── calculators/              Specialist calculators: Grant–Manes, Okazaki, prehydrated 13X and OFAST
│   ├── data/                     Workflow CSV
│   └── app/                      Built workbench page, its examples and third-party licenses
├── tests/                        Tests of the package (pytest)
├── docs/
│   ├── README.md                 Documentation index
│   ├── workflows.md              Workflows by model family with the original papers (generated)
│   ├── guides/                   Workbench, thermodynamic consistency, composer, calibrated consensus, paper benchmark
│   ├── models/                   Equations, inputs and source checks of the models and the specialist calculators
│   ├── literature/               Literature survey and source catalogue
│   └── assets/                   Logo and figures
├── examples/                     Input files and commands of the standard examples and the special cases
├── workbench/                    React source of the workbench
│   └── src/
│       ├── views/                One file for each tab, and sheets/ for the dialogs
│       ├── charts/               SVG charts
│       ├── shared/               Controls, table parts, number format, logo and host functions
│       ├── help/                 Text of the dotted words and the Help sheet
│       ├── python/               Pyodide engine and web worker
│       └── styles/               CSS
├── app/                          Streamlit demo with the same workflow IDs
├── formal/                       One card for each model and hand-written statements for a Lean library
└── tools/                        render_catalog.py (model index) and build_formal_cards.py (formal cards)
```

## Documentation

| Document | Content |
| --- | --- |
| [Documentation index](docs/README.md) | All guides, model notes and the literature survey |
| [Workflows and original papers](docs/workflows.md) | All workflows by model family, with the source paper of each model |
| [Workbench guide](docs/guides/workbench.md) | Start the workbench, input tables, views, temperature fit and the Python driver |
| [Thermodynamic consistency](docs/guides/thermodynamic-consistency.md) | The three consistency conditions and the tests of the screen |
| [Composed workflows](docs/guides/composer.md) | Composed workflows, their IDs and the symmetry test |
| [Calibrated consensus](docs/guides/calibrated-consensus.md) | Equations of the calibrated consensus and the CALF-20 check |
| [Literature survey](docs/literature/README.md) | Sources of the workflows and the models that are not workflows |
| [Paper benchmark](docs/guides/paper-benchmark.md) | Rank, replay and verify the saved CO₂/CH₄ benchmark |
| [Streamlit demo](app/README.md) | Install and use the local Streamlit demo |
| [Workbench source](workbench/README.md) | Folders of the React source, how the page loads the package, the development server and the build |
| [Formal model cards](formal/README.md) | One card for each model with its code, sources and tests, and the statements for a Lean library |
| [Tools](tools/README.md) | `render_catalog.py`, which writes the model index of this README and `docs/workflows.md`, and `build_formal_cards.py`, which writes the formal cards |

The package also includes four specialist calculators with their own inputs (`mixture_isotherms.calculators`): [Grant–Manes for mixed vapours](docs/models/grant-manes.md), [Okazaki for wet activated carbon](docs/models/wet-carbon.md), [CO₂ uptake on prehydrated 13X](docs/models/prehydrated-13x.md) and [OFAST for flexible frameworks](examples/special/ofast/README.md).

## License

MixIsoBench has the [MIT License](LICENSE). The example data have their own sources and conditions. See the guide of each example. The workbench contains third-party software. See [its licenses](src/mixture_isotherms/app/licenses/README.txt).
