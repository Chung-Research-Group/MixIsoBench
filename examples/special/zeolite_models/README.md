# Zeolite 5A: structural inputs

The two files give the structural inputs of the zeolite workflows for 5A. Each file is a `--model-inputs` file for `mixisobench predict`. The script `check.py` compares the two models with the published model curves.

## Source

| File | Workflow | Gases | Source |
| --- | --- | --- | --- |
| `nitta_5a.json` | `Nitta_heterogeneous` | O₂, N₂ at −200 °F | [Nitta, Kuro-Oka & Katayama (1984)](https://doi.org/10.1252/jcej.17.45), Table 2 |
| `ruthven_5a.json` | `Ruthven_cage` | CO, N₂ at 145 K | Ruthven, *Principles of Adsorption and Adsorption Processes* (1984), Table 4.1 |

## Files

The two JSON files have the fields `material`, `components` (in component order) and `conditions`. Each condition gives the `workflow`, the temperature `T_K` (K) and the `parameters`.

| File | Contents |
| --- | --- |
| `nitta_5a.json` | Parameters: `site_capacity_mol_kg` (mol of elementary sites per kg), `site_fractions` (number fractions of the site types), `occupancies` (sites occupied by each component group), `energy_offsets_K` (energy increase over the first site type divided by Boltzmann's constant, K) |
| `ruthven_5a.json` | Parameters: `cage_density_mol_kg` (mol of accessible cages per kg), `molecular_volume_fractions` (effective molecular volume divided by the accessible cage volume, for each component) |
| `check.py` | The comparison script. It uses the published affinities and the published model-curve readings of `tests/test_zeolite_models.py`. |

The folder has no pure-component isotherms. The [note on heterogeneous sites and zeolite cages](../../../docs/models/zeolite-models.md) explains each parameter.

## Run

From the repository root:

```sh
python examples/special/zeolite_models/check.py
```

The script uses the published affinities in place of a fit to pure-component data. It calculates an equimolar gas at 1 atm and compares the adsorbed fractions with the published model curves.

To predict a mixture from your own pure-component isotherms, give the file with `--model-inputs`:

```sh
mixisobench predict --pure-1 O2.csv --pure-2 N2.csv --states states.csv --workflow Nitta_heterogeneous --model-inputs examples/special/zeolite_models/nitta_5a.json --output mixture.csv
```

The material and component names in the pure-component files must agree with the JSON file.
