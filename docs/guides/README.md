# Guides

These guides show how to use the workbench and the command line tool, and how screening and the consensus work.

## Use the tools

| File | Content |
| --- | --- |
| [workbench.md](workbench.md) | The workbench in your browser: how to start it, the input tables, AIF files, the views, the temperature fit and the heat of adsorption, and how to select a workflow without binary data. |
| [composer.md](composer.md) | Composed workflows: a mixture model, a pure-component isotherm for each gas and a fitting procedure, the composed IDs, and the symmetry test of screening. |
| [paper-benchmark.md](paper-benchmark.md) | The commands that rank, replay and verify the saved CO₂/CH₄ benchmark from its Supplementary Data 1 archive. |

## How screening and the consensus work

| File | Content |
| --- | --- |
| [thermodynamic-consistency.md](thermodynamic-consistency.md) | The spreading pressure and the Gibbs adsorption equation, the three consistency conditions, the stability and symmetry tests of screening, and screening with and without the symmetry test on three CO₂/N₂ data sets. |
| [calibrated-consensus.md](calibrated-consensus.md) | The equations of the calibrated consensus, the reason why the NRMSE of the pure-component fit limit of screening is off by default, and the check on the measured CALF-20 example. |

## Change the workbench or the catalogue

| File | Content |
| --- | --- |
| [workbench/README.md](../../workbench/README.md) | The React source of the workbench: its folders, how the page loads the Python package, the development server and the build of the page. |
| [tools/README.md](../../tools/README.md) | `render_catalog.py`, which writes the model index of the README and `docs/workflows.md` from the workflow CSV and checks them. |
