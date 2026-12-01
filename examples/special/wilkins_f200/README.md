# CO₂ and H₂O on F-200 alumina

Run the Wilkins workflow for CO₂ and H₂O at 303.15 K. The authors fitted a single-site BET isotherm to water and a dual-site Langmuir isotherm to CO₂, enforcing a common total capacity of 6.762 mol/kg. The published fit gives CO₂ site capacities of 0.824 and 5.938 mol/kg. The example specifies the reported nonideal coadsorption as prior information, which makes equal-energy sites (EES) the first trial. That choice uses knowledge of this system's mixture measurements. [Wilkins et al., Tables 7–8, Fig. 6](https://doi.org/10.1021/acs.iecr.5c02627)

From this directory, after installing MixIsoBench:

```sh
mixisobench predict --workflow Wilkins_selected --model-inputs model_inputs.json --pure-1 pure_CO2.csv --pure-2 pure_H2O.csv --states states.csv --output predictions.csv
```

**Input files of the decision.** `guide_inputs.json` gives the pure-fit assessments of the two gases and the reported nonideal coadsorption. It is the input of the Wilkins guide. The guide writes the eligible pairings and the first trial (EES):

```sh
mixisobench wilkins guide_inputs.json
```

`--wilkins-decision guide_inputs.json` gives the same decision to `mixisobench predict` at a single temperature. `model_inputs.json` gives the same assessment in the `--model-inputs` format, with the temperature 303.15 K. Use this format for decisions at several temperatures.

**What the example checks.** The two unary files sample the published equations at 31 pressures per gas. They enable a repeatable check of fitting, units and site assignment. They contain calculated values. The separate file `published_parameter_predictions.csv` gives the two loadings computed directly from the printed parameters for all three pairings. For PP or PN, the complete water site competes with one or the other CO₂ site. For EES, water has the same first-layer and upper-layer affinities on both sites, with the CO₂ site capacities. The script `reference.py` regenerates these files and the state coordinates using only Python's standard library. It converts the concentration-based affinities to inverse bar using the ideal-gas law.

**Connection to measurements.** The three states have a CO₂ partial pressure of 1.02125 bar and approximately 4.25%, 45.1% and 81.7% relative humidity. Their pressures and compositions come from rows 3739, 3742 and 3744 of supplementary workbook S8 in the BISON compilation, which digitized Li et al.'s measurements. The near-dry digitized point lies outside the reported wet range and is absent here. At the middle state the EES prediction is 0.418 mol/kg CO₂ and 9.12 mol/kg H₂O. The dotted curves in Wilkins et al., Fig. 6c,d, read approximately 0.42 and 9.1 mol/kg at this humidity. Li et al. measured a different result: the published digitization gives approximately 0.826 and 8.43 mol/kg. Thus reproducing a published prediction and matching an experiment are distinct checks. The state file contains only the evaluation coordinates because the observed coadsorption informed the choice of the first trial. [Li et al., Fig. 6f](https://doi.org/10.1021/la901107s) · [BISON data and supplementary workbook](https://doi.org/10.1021/acs.iecr.1c03876)
