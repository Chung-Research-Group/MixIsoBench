<h1><img src="docs/assets/mixisobench-logo.png" alt="MixIsoBench" width="430"></h1>

MixIsoBench predicts binary gas adsorption from the pure isotherms of the two gases. It fits a catalogue of mixture models to your pure data and calculates the loading of each gas at the temperatures, pressures and gas compositions that you specify. Add independent mixture measurements or simulation results to see which models predict each component accurately over your operating range. Use the command line tool `mixisobench`, the browser app or the Python package `mixture_isotherms`.

## Install

MixIsoBench needs Python 3.10 or later. Clone the repository and install the package:

```sh
git clone https://github.com/Chung-Research-Group/MixIsoBench.git
cd MixIsoBench
python -m pip install .
```

The installation adds the command `mixisobench`. For the tests, install with `python -m pip install ".[test]"` and run `python -m pytest`.

## Quick start

Predict the synthetic CO₂/CH₄ example with three workflows:

```sh
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed --output predictions.csv --comparison comparison.csv
```

`predictions.csv` gives the loading of each gas for each workflow and state, and `comparison.csv` gives the MAE and MAPE of each workflow, with ranks, on the reference loadings that all the compared workflows support.

| To | Do this |
| --- | --- |
| Use your own data | Supply two pure isotherms (`T_K`, `f_bar`, `q_mol_kg`) and a table of states (`T_K`, `P_bar_abs`, `y1`, optional reference loadings). See [input files and units](examples/synthetic/README.md) and [AIF input files](docs/workbench.md#aif-files). |
| Select all numbered workflows | Use `--workflow all`. `mixisobench workflows --format grouped` lists the catalogue. |
| Calibrate the models that need binary data | Use `--calibration` with independent binary states that give both component loadings. |
| Compare models without binary data | Compare the predictions. The column `outside_pure_range` shows extrapolation. See [select a workflow without binary data](docs/workbench.md#select-a-workflow-without-binary-data). |
| Fit a temperature term or the heat of adsorption | Supply pure isotherms at two temperatures or more. Use `--temperature-fit heat` or `mixisobench heat`. See [temperature fit](docs/workbench.md#temperature-fit). |
| Check thermodynamic consistency | The screen tests the pure-component limits, the stability and the symmetry (Gibbs adsorption equation) of each workflow. See [thermodynamic consistency of mixture models](docs/thermodynamic-consistency.md). |
| Combine a pure isotherm for each gas with a mixture rule | Use a composed ID, for example `--workflow C-IAST-DSL-L-free`, or **Compose a workflow** in the browser app. See [composed workflows and the symmetry test](docs/composer.md). |

## Browser app

```sh
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it. The page runs this package in your browser, so your data stay on your computer. Load two pure isotherms and select workflows. The page draws the loading surfaces, screens the workflows, shows where the model forms disagree and ranks the workflows against binary reference loadings. [Workbench guide](docs/workbench.md) · [Streamlit app](app/README.md)

## Models

The catalogue contains **114 workflows for 64 models in eight families**. Each workflow specifies its pure inputs, mixing rule and any independent measurements it requires. [Workflows and original papers](docs/workflows.md) · [Literature survey](docs/literature/README.md) · [Workflow CSV](src/mixture_isotherms/data/workflows.csv)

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

The special cases need more inputs or a separate calculator.

| Example | System | Calculation |
| --- | --- | --- |
| [Generalized BET](examples/special/gbet_anatase) | O₂/N₂ on anatase, 78.2 K | `gBET_VLE` with dew-point inputs |
| [Grant–Manes](examples/special/grant_manes) | Ethane/ethylene on BPL activated carbon, 212.7 K | Adsorption potential calculator for vapour mixtures |
| [Wilkins F-200](examples/special/wilkins_f200) | CO₂/H₂O on F-200 alumina, 303.15 K | `Wilkins_selected` (workflow 67) and its site pairing |
| [Zeolite models](examples/special/zeolite_models) | O₂/N₂ and CO/N₂ on zeolite 5A | Structural inputs for `Nitta_heterogeneous` and `Ruthven_cage` |
| [Prehydrated 13X](examples/special/prehydrated_13x) | CO₂ on zeolite 13X with an initial water loading | Calculator for CO₂ uptake on prehydrated 13X |
| [Wet carbon](examples/special/wet_carbon) | Solvent and water on wet activated carbon, synthetic inputs | Okazaki calculator |
| [Multispace adsorption](examples/special/msam/) | C₂H₆/CH₄ on BPL carbon at three temperatures | Reproduce the pure-loading and mixture-selectivity curves with the published temperature dependence |
| [Zeolite cavity filling](docs/models/multispace-and-cavity.md#ordered-filling-in-a-zeolite-cage) | N₂/Ar on NaX at 160 K | Fit occupancy-dependent free energies from unary data and predict binary selectivity |
| [Flexible-framework OFAST](examples/special/ofast/) | CO₂/CH₄ on MIL-53(Al) at 304 K | Calculate phase-specific loadings and the stable pore structure from phase-resolved inputs |

The [examples index](examples/README.md) gives the files and the commands of each example.

## Documentation

The [documentation index](docs/README.md) lists the guides, the model notes and the literature survey. The package also includes three specialist calculators with their own inputs: [Grant–Manes for mixed vapours](docs/models/grant-manes.md), [Okazaki for wet activated carbon](docs/models/wet-carbon.md) and [CO₂ uptake on prehydrated 13X](docs/prehydrated-13x.md).

## License

MixIsoBench has the [MIT License](LICENSE). The example data have their own sources and conditions; see the guide of each example. The browser app contains third-party software; see [its licences](src/mixture_isotherms/app/licenses/README.txt).
