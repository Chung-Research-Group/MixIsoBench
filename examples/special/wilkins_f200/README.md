# F-200 alumina: CO₂ and H₂O at 303.15 K

This example runs the Wilkins workflow (`Wilkins_selected`, workflow 67) for CO₂ and H₂O at 303.15 K. It shows the site pairing with a recorded decision.

## Source

- [Wilkins et al., Tables 7–8, Fig. 6](https://doi.org/10.1021/acs.iecr.5c02627): the published pure-component fits. The authors fitted a single-site BET isotherm to water and a dual-site Langmuir isotherm to CO₂, with a common total capacity of 6.762 mol/kg. The published fit gives CO₂ site capacities of 0.824 and 5.938 mol/kg.
- [Li et al., Fig. 6f](https://doi.org/10.1021/la901107s): the measurements of the three data points.
- [BISON data and supplementary workbook](https://doi.org/10.1021/acs.iecr.1c03876): rows 3739, 3742 and 3744 of supplementary workbook S8, which digitized the measurements of Li et al. The pressures and compositions of the data points come from these rows.

## Files

Component 1 is CO₂ and component 2 is H₂O.

| File | Contents | Columns and units |
| --- | --- | --- |
| `pure_CO2.csv` | 31 points calculated from the published CO₂ fit | `material`, `component`, `T_K` (K), `f_bar` (bar), `q_mol_kg` (mol/kg) |
| `pure_H2O.csv` | 31 points calculated from the published H₂O fit | The same columns as `pure_CO2.csv` |
| `states.csv` | Three data points. The CO₂ partial pressure is 1.02125 bar. The relative humidity is approximately 4.25%, 45.1% and 81.7%. | `material`, `state_id`, `T_K` (K), `P_bar_abs` (total pressure, bar), `y1` (gas-phase mole fraction of CO₂) |
| `published_parameter_predictions.csv` | The two loadings calculated directly from the printed parameters, for the three pairings PP, PN and EES at each data point | `state_id`, `pairing`, `q_CO2_mol_kg`, `q_H2O_mol_kg` (mol/kg) |
| `guide_inputs.json` | The input of the Wilkins guide: the pure-component fit assessment of each gas (`name`, `isotherm_type`, `fit_stage`, `single_model`), the reported nonideal coadsorption (`coadsorption`) and its basis (`evidence`) | |
| `model_inputs.json` | The same assessment in the `--model-inputs` format, for the temperature 303.15 K (`material`, `components`, `conditions` with `workflow`, `T_K` and `parameters`) | |
| `reference.py` | Writes the two pure-component files, `states.csv` and `published_parameter_predictions.csv` again, with the Python standard library only | |

## Run

From the repository root:

```sh
mixisobench predict --workflow Wilkins_selected --model-inputs examples/special/wilkins_f200/model_inputs.json --pure-1 examples/special/wilkins_f200/pure_CO2.csv --pure-2 examples/special/wilkins_f200/pure_H2O.csv --states examples/special/wilkins_f200/states.csv --output predictions.csv
```

The Wilkins guide reads `guide_inputs.json` and writes the eligible pairings and the first trial (EES):

```sh
mixisobench wilkins examples/special/wilkins_f200/guide_inputs.json
```

`--wilkins-decision examples/special/wilkins_f200/guide_inputs.json` gives the same decision to `mixisobench predict` at a single temperature. Use the `--model-inputs` format of `model_inputs.json` for decisions at more than one temperature.

## Notes

**Prior information.** The example gives the reported nonideal coadsorption as prior information. Thus equal-energy sites (EES) is the first trial. This choice uses knowledge of the mixture measurements of this system. For this reason, `states.csv` contains only the evaluation coordinates.

**What the example checks.** The two unary files sample the published equations at 31 pressures for each gas. They give a repeatable check of the fitting, the units and the site assignment. They contain calculated values. For PP or PN, the complete water site competes with one or the other CO₂ site. For EES, water has the same first-layer and upper-layer affinities on both sites, with the CO₂ site capacities. `reference.py` converts the concentration-based affinities to inverse bar with the ideal-gas law.

**Connection to measurements.** The near-dry digitized point is outside the reported wet range and is not in this example. At the middle data point, the EES prediction is 0.418 mol/kg CO₂ and 9.12 mol/kg H₂O. The dotted curves in Wilkins et al., Fig. 6c,d, read approximately 0.42 and 9.1 mol/kg at this humidity. Li et al. measured a different result: the published digitization gives approximately 0.826 and 8.43 mol/kg. Thus the reproduction of a published prediction and the agreement with an experiment are different checks.
