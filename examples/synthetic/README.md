# Synthetic: CO₂ and CH₄ at 300 K

Use this example to check the software, the units, the score tables and the binary calibration. All loadings and process-condition labels in this folder are synthetic. They do not describe AFG, GIS or an experiment. The example cannot show which model is better on a real adsorbent.

## Source

Synthetic data, no publication. The pure-component loadings and the binary loadings come from a two-site Langmuir equation:

- Site capacities: 1.0 and 0.7 mol/kg.
- Site affinities (bar⁻¹): 6.0 and 0.14 for CO₂, 1.15 and 0.055 for CH₄.
- For each site s, the contribution to the binary uptake of gas i is q_s b_si f_i / (1 + b_s1 f_1 + b_s2 f_2).

Thus the reference follows the aligned-site competition model on purpose.

## Files

Component 1 is CO₂ and component 2 is CH₄. All rows are at 300 K, except one process condition at 310 K.

| File | Contents | Columns and units |
| --- | --- | --- |
| `pure_1.csv` | Pure CO₂ isotherm, 14 points | `material`, `component`, `T_K` (K), `f_bar` (fugacity, bar), `q_mol_kg` (absolute loading, mol/kg) |
| `pure_2.csv` | Pure CH₄ isotherm, 14 points | The same columns as `pure_1.csv` |
| `states.csv` | Four process conditions without reference loadings. The condition `missing-T` is at 310 K, where the pure-component files have no data. | `material`, `state_id`, `design_id`, `step`, `cell`, `T_K` (K), `P_bar_abs` (absolute total pressure, bar), `y1` (gas-phase mole fraction of component 1) |
| `validation.csv` | Four binary data points with reference loadings. Two rows give both components, one row gives component 1 only and one row gives the total only. | `material`, `state_id`, `T_K`, `P_bar_abs`, `y1`, `q1_ref_mol_kg`, `q2_ref_mol_kg`, `q_total_ref_mol_kg` (absolute loadings, mol/kg; empty if not known) |
| `calibration.csv` | Ten binary data points from the same equation, for the binary-fitted workflows | `material`, `state_id`, `T_K`, `P_bar_abs`, `y1`, `q1_ref_mol_kg`, `q2_ref_mol_kg` |

The pure-component files give the absolute adsorption per kilogram of adsorbent at the fugacity f. For ideal gases, the CLI calculates the two partial fugacities as y1 P and (1 − y1) P. A file can contain more than one temperature. A prediction needs pure-component data for both gases at the temperature of the data point.

The columns `material`, `component_1` and `component_2` are optional in the files of `--states` and `--calibration`. If they are there, they must agree with the pure-component files and with each other. If the pure-component files have no labels, the CLI copies the labels of the `--states` or `--calibration` file into the output.

## Run

From the repository root:

```sh
mixisobench workflows
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/states.csv --output states_predictions.csv
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow IAST_tabulated --output validation_predictions.csv --summary validation_scores.csv
```

To fit binary interaction parameters, add the calibration file:

```sh
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --calibration examples/synthetic/calibration.csv --states examples/synthetic/validation.csv --workflow IAST_T --workflow RAST_T --output independent_predictions.csv --summary independent_scores.csv
```

To compare workflows on the same observations, add `--comparison common_scores.csv`. For example, run the validation command again with `--workflow DSL_free_aligned --workflow IAST_L --comparison common_scores.csv`.

In the browser workbench, select **Synthetic: CO2 and CH4** and **Load example**.

## Notes

**Process conditions.** The condition at 310 K shows how the CLI reports missing data. Each output row keeps the `state_id`, `design_id`, `step` and `cell` identifiers of the process condition. The CLI calculates the equilibrium at the supplied conditions. These rows are not a cyclic process simulation.

**Errors and scores.** When a row gives both component loadings, their sum is the total reference, unless the row gives a separate total. A total alone cannot identify the component errors. The signed error is predicted minus reference. MAPE uses the absolute error divided by a positive reference. Missing references, and percentage errors at a reference of zero, stay blank.

The score file counts the data points, the predictions, the extrapolated predictions and the observations, by quantity and model. MAE and MAPE include only finite predictions inside the pure-input range of that workflow. Before you rank different workflows, check the counts or compare the rows on a shared set of supported `state_id` values. Tabulated IAST needs the pure-component fugacity that gives the mixture spreading pressure. A valid gas partial pressure can still need an extrapolation of that pure-component fugacity. Rows above the upper tabulated range get a status and blank predictions.

**Common scores.** The `--summary` table gives each workflow its own supported observations. A direct comparison of those means can be misleading when the available observations are different. The common scores table gives the number of shared observations and identifies the workflows that the comparison excludes. Use the component scores to see which gas causes the difference. Use the paired score when both reference component loadings are available.

**Calibration.** Each binary calibration row needs both `q1_ref_mol_kg` and `q2_ref_mol_kg` (absolute, mol/kg). Calibration and evaluation use the same component order, gas-phase mole fraction and ideal-gas pressure convention. Each fit uses only the calibration rows at its temperature. Workflows that need only pure-component data use no binary loadings, also when calibrated models run in the same command. The CLI refuses an overlap between a calibration data point and an evaluation data point, also for rows without reference loadings. It compares the numerical coordinates and ignores the `state_id` values, with absolute tolerances of 0.00001 K, 0.000001 bar and 0.0000001 in mole fraction. For a stronger validation, use separate experiments or independently held-out observations.

**Area ratios.** The Chen generalized Langmuir forms need `--area-ratios R1 R2`. Each positive dimensionless ratio is the molecular area of the adsorbate divided by the vacancy area. Supply physical values for your system. The synthetic Langmuir equation gives no molecular areas.

**Workflow selection.** By default, the CLI runs the available forms that need only pure-component data, and the available binary fits when you supply a calibration file. Use repeated `--workflow` options to select forms. With `--workflow all`, the output has a row for each numbered catalogue workflow at each data point. A workflow that needs other inputs (for example a temperature-specific binary calibration or molecular areas), an unavailable routine, a failed fit or an unsupported prediction gets a status and blank prediction fields. Tabulated IAST is an extra control that you select separately. New pure-component fits use the portable implementation and its fitting conventions. The [paper benchmark](../../docs/guides/paper-benchmark.md) gives the commands that reproduce the archived workflow scores from the saved predictions.
