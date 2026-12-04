# Examples

Each folder holds the input files of one example. The README of each folder gives the source of the data, the files with their columns and units, and the commands.

Install MixIsoBench with `python -m pip install .`. Run the commands from the repository root. The commands write their output files in the current directory.

The tests, the browser workbench and the documentation read these files by their paths. Do not move or rename a folder or a data file.

## Standard comparisons

These examples give two pure-component isotherms and a table of binary data points. Use them to compare the numbered workflows on the same data points.

| Folder | Material and gases | What it shows | Workflows and checks that use it |
| --- | --- | --- | --- |
| [synthetic](synthetic/README.md) | Synthetic adsorbent; CO₂ and CH₄ at 300 K | The input files and units, the score tables and the binary calibration. The data come from a two-site Langmuir equation. | `IAST_L`, `DSL_free_aligned` and `IAST_tabulated` in the command of its README; `IAST_T` and `RAST_T` with `calibration.csv`. Browser workbench example. The test workflow (`.github/workflows/tests.yml`) and the tests `test_cli.py`, `test_web.py`, `test_aif.py`, `test_composer.py`, `test_century_dispatch.py` and `test_sochard_cli.py`. |
| [calf20_co2_n2](calf20_co2_n2/README.md) | Structured CALF-20; CO₂ and N₂, pure-component isotherms at 25 to 100 °C | Measured pure-component isotherms and seven binary data points from column breakthrough (Nguyen et al., 2022). `validation_22C.csv` gives the data points at 22 °C for a fit with a temperature term. | All workflows that need only pure-component data and that the inputs support (default selection). Two browser workbench examples. `test_workbench.py`. |

The browser workbench loads copies of these two examples from `src/mixture_isotherms/app/example/`. `tests/test_workbench.py` makes sure that the copies are equal to the files in this folder.

## Special cases

These examples need inputs in addition to two pure-component isotherms, or they use a specialist calculator. The specialist calculators are not part of the workflow ranking.

| Folder | Material and gases | What it shows | Workflows and checks that use it |
| --- | --- | --- | --- |
| [gbet_anatase](special/gbet_anatase/README.md) | Anatase; O₂ and N₂ at 78.2 K | Mixed-gas generalized BET with a supplied dew point, compared with the authors' model curves | `gBET_VLE` with `--gbet-input`. `test_gbet.py`, `test_gbet_cli.py`. |
| [wilkins_f200](special/wilkins_f200/README.md) | F-200 alumina; CO₂ and H₂O at 303.15 K | Site pairing of the Wilkins workflow with a recorded decision | `Wilkins_selected` (67) with `--model-inputs`; the guide `mixisobench wilkins`. `test_wilkins_cli.py`, `test_wilkins_workflow.py`, `test_wilkins_prediction.py`. |
| [zeolite_models](special/zeolite_models/README.md) | Zeolite 5A; O₂ and N₂ (Nitta), CO and N₂ (Ruthven) | Structural inputs, compared with the published model curves | `Nitta_heterogeneous` and `Ruthven_cage` with `--model-inputs`. `check.py`. |
| [grant_manes](special/grant_manes/README.md) | BPL activated carbon; ethane and ethylene at 212.7 K | Adsorption potential with one characteristic curve | Calculator `mixture_isotherms.calculators.grant_manes`. `test_grant_manes.py`. |
| [prehydrated_13x](special/prehydrated_13x/README.md) | Zeolite 13X; CO₂ with a known initial water loading | The CO₂ uptake at one measured condition | Calculator `mixture_isotherms.calculators.prehydrated_13x`. |
| [wet_carbon](special/wet_carbon/README.md) | Wet activated carbon; a solvent and water (synthetic values) | The input file of the Okazaki, Tamon and Toei calculator | Calculator `mixture_isotherms.calculators.okazaki`. |
| [msam](special/msam/README.md) | BPL activated carbon; CH₄ and C₂H₆ at 308.15, 333.15 and 373.15 K | Pure-component loadings and C₂H₆/CH₄ selectivity with the published temperature law | The multispace model of `MSAM_Jensen` with a supplied wall fraction. `check.py`. |
| [ofast](special/ofast/README.md) | MIL-53(Al); CO₂ and CH₄ at 304 K | Pore closure and reopening induced by CO₂/CH₄, from phase-specific Langmuir inputs | Calculator `mixture_isotherms.calculators.ofast`. `mil53.py`. |
