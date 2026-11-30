<h1><img src="docs/assets/mixisobench-logo.png" alt="MixIsoBench" width="430"></h1>

**Benchmarking mixture adsorption isotherm models.** Supply two pure-component isotherms and a set of gas compositions and pressures to predict how much of each gas a solid adsorbs. Supply independently measured or simulated binary loadings at those conditions to calculate prediction errors.

The [local browser app](app/README.md) accepts the same CSV files as the CLI, plots gas loadings and adsorbed mole fractions, and exports predictions and errors.

## Which mixture models are included?

The original benchmark implements **17 model forms in 44 workflows**. Nine additional literature workflows bring the selectable total to **53**, alongside a tabulated IAST control. Of the 53, Talu SPD predicts adsorbed mole fractions, and CAMT needs the inventory of shared adsorption sites. A workflow specifies the pure-isotherm fits, mixture rule and any additional fitting data. Six original workflows, for example, use IAST with different pure isotherms.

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

Three additional selections cover the remaining equilibrium models used by Yancey et al. for HFC-125/HFC-32 on zeolite 5A. Select `IAST_JS` for IAST with Jensen–Seaton pure isotherms, `RAST_DSL_mNRTL` for DSL with modified NRTL, or `RAST_DSL_SPD` for DSL with Talu's SPD model of adsorbed-phase composition. [Equations, calibration and output](docs/workflows.md#additional-literature-workflows) · [Yancey et al.](https://doi.org/10.1021/acs.langmuir.2c01491)

The additional models also cover multiregion adsorption, local equilibrium on surfaces with a distribution of adsorption energies, and lateral interactions on a common lattice. `--workflow all` selects the original 44. `--workflow extended` includes all implemented literature additions. [Models, input requirements and source equations](docs/coverage-extensions.md)

## Run the example

```sh
git clone https://github.com/Chung-Research-Group/MixIsoBench.git
cd MixIsoBench
python -m pip install .
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed --output predictions.csv --summary scores.csv --comparison comparison.csv
```

Open `predictions.csv` to compare component loadings at each condition. In `scores.csv`, MAE is the mean absolute error in mol/kg of adsorbent. MAPE expresses the error as a percentage of a positive reference loading. A model that covers fewer pressures may have a smaller error simply because it was tested on easier conditions. For model selection, use the `component_mean` rows in `comparison.csv`. They rank the mean of the two component errors on conditions supported by every model in the comparison. Inspect the reported coverage alongside the rank. [Synthetic example and units](examples/synthetic/README.md)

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

An optional archive reader can rescore saved model predictions from a separately supplied companion dataset. All input data distributed in this repository are synthetic. [Archive format and reproduction commands](docs/paper-benchmark.md)

## Run the tests

```sh
python -m pip install ".[test]"
python -m pytest -q
```
