<h1><img src="docs/assets/mixisobench-logo.png" alt="MixIsoBench" width="430"></h1>

**Benchmarking mixture adsorption isotherm models.** Supply two pure-component isotherms and a set of gas compositions and pressures to predict how much of each gas a solid adsorbs. Supply independently measured or simulated binary loadings at those conditions to calculate prediction errors.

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

`mixisobench workflows` lists 44 fitting and mixing workflows across 17 model categories. The registry links each form to its sources and identifies data used for calibration. `IAST_tabulated` is a separate control for testing how a parametric pure fit affects the mixture prediction. To test site pairing with the same pure fits, compare `DSL_free_aligned` and `DSL_free_crossed`. Both assignments can reproduce the two pure curves. Only independent mixture data can establish which assignment better predicts a given binary loading. [Workflow registry](src/mixture_isotherms/data/workflows.csv)

The CLI assumes ideal-gas partial fugacities, absolute component uptake in mol/kg and one pair of pure isotherms per evaluation temperature. Gas 1 in the pure file corresponds to `y1` and `q1_ref_mol_kg` throughout. The generalized Langmuir workflows also require molecular footprint ratios. `--workflow all` reports the status of every workflow, including missing inputs or a fit that failed. [CLI and calibration examples](examples/synthetic/README.md)

An optional archive reader can rescore saved model predictions from a separately supplied companion dataset. All input data distributed in this repository are synthetic. [Archive format and reproduction commands](docs/paper-benchmark.md)

## Run the tests

```sh
python -m pip install ".[test]"
python -m pytest -q
```
