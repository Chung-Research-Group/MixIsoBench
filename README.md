<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/mixisobench-logo-dark.svg">
    <img src="docs/assets/mixisobench-logo.svg" alt="MixIsoBench" width="430">
  </picture>
</h1>

**Benchmarking mixture adsorption isotherm models.** Supply two pure-component isotherms and a set of gas compositions and pressures to predict how much of each gas a solid adsorbs. Supply independently measured or simulated binary loadings at those conditions to calculate prediction errors.

## Which mixture models are included?

MixIsoBench implements **17 mixture model forms in 44 workflows**. A workflow specifies how to fit the pure isotherms, how to combine them and, where needed, which parameters to fit to binary data. For example, six workflows use the same IAST mixing rule. They use Langmuir, dual-site Langmuir, Sips, thermodynamic Langmuir or Toth pure isotherms, with two choices for the upper bound on the Toth exponent (`t ≤ 1` or `t ≤ 5`).

| Model family | Mixture model forms (number of workflows per form) | Workflows |
| --- | --- | ---: |
| [Adsorbed solution theories](docs/workflows.md#adsorbed-solution-theories) | Ideal adsorbed solution theory **(IAST, 6)**, segregated IAST **(SIAST, 2)**, real adsorbed solution theory **(RAST, 3)**, adsorbed solution theory with an adsorbed-phase NRTL activity model **(AST-aNRTL, 1)** | 12 |
| [Langmuir-type models](docs/workflows.md#langmuir-type-forms) | Extended Langmuir **(2)**, loading-ratio correlation **(LRC, 2)**, competitive Toth **(2)**, extended dual-site Langmuir **(EDSL, 5)** | 11 |
| [Size-corrected explicit models](docs/workflows.md#size-corrected-explicit-forms) | LeVan–Vermeulen approximation **(1)**, size-corrected extended Langmuir **(4)**, segregated explicit isotherm **(SEI, 2)** | 7 |
| [Lattice and exchange models](docs/workflows.md#lattice-and-exchange-models) | Wilson vacancy solution theory **(VST, 2)**, Flory–Huggins VST **(2)**, multisite Langmuir **(1)** | 5 |
| [Multilayer models](docs/workflows.md#multilayer-forms) | Extended single-site BET **(2)**, extended dual-site BET **(5)** | 7 |
| [Local-composition models](docs/workflows.md#local-composition-models) | Chen generalized Langmuir **(gL, 2)** | 2 |

**What data do I need?** Forty workflows fit parameters without binary loadings. Three RAST workflows and one Chen gL workflow fit interaction parameters to binary data. Both Chen variants also need the two molecular footprint ratios relative to a vacancy. An additional IAST control, `IAST_tabulated`, interpolates the supplied pure data and is counted separately from the 44.

[Browse all 44 workflow IDs, fitting choices and model references](docs/workflows.md), or run `mixisobench workflows --format grouped` to see them by model in the terminal.

## Run the example

```sh
git clone https://github.com/Chung-Research-Group/MixIsoBench.git
cd MixIsoBench
python -m pip install .
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed --output predictions.csv --summary scores.csv --comparison comparison.csv
```

Open `predictions.csv` to compare component loadings at each condition. In `scores.csv`, MAE is the mean absolute error in mol/kg of adsorbent. MAPE expresses the error as a percentage of a positive reference loading. A model that covers fewer pressures may have a smaller error simply because it was tested on easier conditions. For model selection, use the `component_mean` rows in `comparison.csv`. They rank the mean of the two component errors on conditions supported by every model in the comparison. Inspect the reported coverage alongside the rank. [Synthetic example and units](examples/synthetic/README.md)

## Use the workbench

The workbench is a browser app for the same calculations. Load two pure isotherms, select workflows and it draws the loading surface of each gas over pressure and composition. It also screens the workflows, shows where the model forms disagree and, if you load binary reference loadings, ranks the workflows.

```sh
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it. The page runs this package in the browser with [Pyodide](https://pyodide.org), so your data stay on your computer. It needs network access to load the Python runtime. [Workbench guide](docs/workbench.md)

## Choose a calculation

| Data available | What you can calculate |
| --- | --- |
| Two pure isotherms at the same temperature | Binary predictions, the spread between models, and where an input is extrapolated |
| Pure isotherms and independent binary measurements | Component errors at the measured conditions, or total-loading error if only total uptake was measured |
| Additional binary calibration data | Fit mixture interaction parameters for RAST or generalized Langmuir and test predictions on separate conditions |
| Temperature, pressure and composition from a column simulation | Equilibrium loadings at the supplied conditions. A cyclic process model is required to calculate product purity, recovery or cost. |

- **Pure-isotherm fit.** Compare `IAST_DSL` with `IAST_tabulated` at the same mixture conditions to see how the dual-site Langmuir fit affects IAST predictions.
- **Mixing rule and binary calibration.** Compare `IAST_T` and `RAST_T`. Both use the same Toth pure fits. RAST also fits a spreading-pressure-dependent Wilson activity model to separate binary data.
- **Site pairing.** Compare `DSL_free_aligned` and `DSL_free_crossed`. These EDSL workflows use identical pure fits and pair their high- and low-affinity terms differently.

The [machine-readable registry](src/mixture_isotherms/data/workflows.csv) gives the model form, fitting procedure and sources for each workflow.

The CLI assumes ideal-gas partial fugacities, absolute component uptake in mol/kg and one pair of pure isotherms per evaluation temperature. Gas 1 in the pure file corresponds to `y1` and `q1_ref_mol_kg` throughout. The generalized Langmuir workflows also require molecular footprint ratios. `--workflow all` reports the status of every workflow, including missing inputs or a fit that failed. [CLI and calibration examples](examples/synthetic/README.md)

An optional archive reader can rescore saved model predictions from a separately supplied companion dataset. With `--temperature-fit heat`, each workflow is fitted at a reference temperature, and one heat of adsorption for each gas gives the other temperatures. These are the steps of HeatFit in [AIM](https://github.com/Chung-Research-Group/AIM). Each workflow then also predicts at a temperature without pure data. With `--temperature-fit sites`, the 18 workflows with a Langmuir or dual-site Langmuir pure isotherm fit all temperatures together with b(T) = b0 exp(−ΔU/(RT)) for each site. `mixisobench heat --pure-1 A.csv --pure-2 B.csv --output heat.csv` writes the heat of each gas for each workflow; with `--virial N_A N_B` it also fits the virial equation, which gives the heat as a function of loading. See the [workbench guide](docs/workbench.md#views). `--pure-1`, `--pure-2`, `--states` and `--calibration` also accept an Adsorption Information File (AIF) in place of a CSV table; see the [workbench guide](docs/workbench.md#aif-files). The input data in `examples/synthetic` are synthetic. The input data in `examples/calf20_co2_n2` are measured data from the paper that its README cites. [Archive format and reproduction commands](docs/paper-benchmark.md)

## Run the tests

```sh
python -m pip install ".[test]"
python -m pytest -q
```
