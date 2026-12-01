# Zeolite 5A structural inputs

The two files give the structural inputs of the zeolite workflows for 5A. Each file is a `--model-inputs` file for `mixisobench predict`.

| File | Workflow | Gases | Source |
| --- | --- | --- | --- |
| `nitta_5a.json` | `Nitta_heterogeneous` | O₂, N₂ at −200 °F | [Nitta, Kuro-Oka & Katayama (1984)](https://doi.org/10.1252/jcej.17.45), Table 2 |
| `ruthven_5a.json` | `Ruthven_cage` | CO, N₂ at 145 K | Ruthven, *Principles of Adsorption and Adsorption Processes* (1984), Table 4.1 |

The folder has no pure isotherms. The script `check.py` uses the published affinities in place of a fit to pure data. It calculates an equimolar gas at 1 atm and compares the adsorbed fractions with the published model curves. From the repository root, run

    python examples/special/zeolite_models/check.py

To predict a mixture from your own pure isotherms, give the file with `--model-inputs`:

    mixisobench predict --pure-1 O2.csv --pure-2 N2.csv --states states.csv --workflow Nitta_heterogeneous --model-inputs examples/special/zeolite_models/nitta_5a.json --output mixture.csv

The material and component names in the pure files must agree with the JSON file. See [heterogeneous sites and zeolite cages](../../../docs/models/zeolite-models.md).
