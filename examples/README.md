# Examples

Install MixIsoBench with `python -m pip install .`. Run each command from the repository root. The commands write their output files in the current directory.

The standard comparisons give two pure isotherms and binary states. They compare the numbered workflows on the same states. The special cases need inputs in addition to two pure isotherms, or they use a specialist calculator. The specialist calculators are not part of the workflow ranking.

## Standard comparisons

| Example | What it shows | Data source | Workflows | Command |
| --- | --- | --- | --- | --- |
| [synthetic](synthetic/README.md) | CO₂ and CH₄ at 300 K. Checks the software, the units, the score tables and the binary calibration. | Synthetic, from a two-site Langmuir equation | Pure-data workflows (the command selects `IAST_L`, `DSL_free_aligned` and `IAST_tabulated`). Binary-fitted workflows with `calibration.csv`. | `mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow IAST_tabulated --output validation_predictions.csv --summary validation_scores.csv` |
| [calf20_co2_n2](calf20_co2_n2/README.md) | CO₂ and N₂ on structured CALF-20. Pure isotherms at 25 to 100 °C and seven binary states from column breakthrough. `validation_22C.csv` gives the states at 22 °C for use with `--temperature-fit heat`. | Measured (Nguyen et al., Chem. Eng. J. 442 (2022) 136263) | All pure-data workflows that the inputs support (default selection), with common scores | `mixisobench predict --pure-1 examples/calf20_co2_n2/pure_1.csv --pure-2 examples/calf20_co2_n2/pure_2.csv --states examples/calf20_co2_n2/validation.csv --output predictions.csv --summary scores.csv --comparison common_scores.csv` |

The browser workbench loads a copy of these two examples.

## Special cases

| Example | What it shows | Data source | Workflow or calculator | Command |
| --- | --- | --- | --- | --- |
| [gbet_anatase](special/gbet_anatase/README.md) | O₂ and N₂ on anatase at 78.2 K. Mixed-gas generalized BET with a supplied dew point. Compares with the authors' model curves. | Published parameters and readings of the published curves | `gBET_VLE` with `--gbet-input` | `mixisobench predict --workflow gBET_VLE --pure-1 examples/special/gbet_anatase/pure_1.csv --pure-2 examples/special/gbet_anatase/pure_2.csv --states examples/special/gbet_anatase/states.csv --gbet-input examples/special/gbet_anatase/parameters.json --output predictions.csv` |
| [wilkins_f200](special/wilkins_f200/README.md) | CO₂ and H₂O on F-200 alumina at 303.15 K. Site pairing of the Wilkins workflow with a recorded decision. | Published parameters (the pure files sample the published fits). State coordinates from measured data. | `Wilkins_selected` (67) with `--model-inputs`. The guide `mixisobench wilkins` reads `guide_inputs.json`. | `mixisobench predict --workflow Wilkins_selected --model-inputs examples/special/wilkins_f200/model_inputs.json --pure-1 examples/special/wilkins_f200/pure_CO2.csv --pure-2 examples/special/wilkins_f200/pure_H2O.csv --states examples/special/wilkins_f200/states.csv --output predictions.csv` |
| [zeolite_models](special/zeolite_models/README.md) | Structural inputs for zeolite 5A: Nitta multisite (O₂ and N₂) and Ruthven cage (CO and N₂). The script compares with the published model curves. | Published parameters | `Nitta_heterogeneous` and `Ruthven_cage` with `--model-inputs` | `python examples/special/zeolite_models/check.py` |
| [grant_manes](special/grant_manes/README.md) | Ethane and ethylene on BPL activated carbon at 212.7 K. Adsorption potential with one characteristic curve. | Published parameters. Fluid properties calculated with CoolProp. | Calculator `mixture_isotherms.grant_manes` | `python -m mixture_isotherms.grant_manes examples/special/grant_manes/bpl_ethane_ethylene.json` |
| [prehydrated_13x](special/prehydrated_13x/README.md) | CO₂ on zeolite 13X with a known initial water loading, at one measured condition. | Published parameters. Measured points for comparison. | Calculator `mixture_isotherms.prehydrated_13x` | `python -m mixture_isotherms.prehydrated_13x --temperature-K 343.15 --co2-partial-pressure-bar 0.1 --initial-water-fraction 0.165` |
| [wet_carbon](special/wet_carbon/README.md) | Solvent and water on wet activated carbon (Okazaki, Tamon and Toei). Shows the input file. | Synthetic | Calculator `mixture_isotherms.okazaki` | `python -m mixture_isotherms.okazaki --states examples/special/wet_carbon/states.csv --out uptake.csv` |
| [msam](special/msam/README.md) | CH₄/C₂H₆ selectivity on BPL carbon at three temperatures | Published coefficients and model curves | `MSAM_Jensen` with a supplied wall fraction | `python examples/special/msam/check.py` |
| [ofast](special/ofast/README.md) | CO₂/CH₄-induced pore closure and reopening in MIL-53(Al) at 304 K | Published phase-specific Langmuir coefficients and empty-host energy | Calculator `mixture_isotherms.ofast` | `python examples/special/ofast/mil53.py` |
