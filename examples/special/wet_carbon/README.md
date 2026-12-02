# Wet activated carbon: solvent and water, input format

This example shows the input file of the wet-carbon calculator of Okazaki, Tamon and Toei (`mixture_isotherms.calculators.okazaki`). Use the file to check the column names, the units and the arithmetic of the calculator.

## Source

Synthetic. All values in `states.csv` are the input values of `tests/test_okazaki.py`. They do not describe a real solvent or carbon. The model is from Okazaki, Tamon and Toei ([original article](https://doi.org/10.1252/jcej.11.209)).

## Files

| File | Contents | Columns and units |
| --- | --- | --- |
| `states.csv` | One data point, `synthetic_1`, on the adsorption branch | `state_id`, `branch` (`adsorption` or `desorption`), `pure_solvent_g_g` (solvent uptake on dry carbon, g/g), `liquid_isotherm_g_g` (solvent adsorption from the bulk liquid, g/g), `condensed_volume_cm3_g` (condensed pore volume, cm³/g of dry carbon), `wet_area_fraction`, `liquid_solvent_volume_fraction` (solvent volume fraction of the free liquid), `solvent_density_g_cm3` and `water_density_g_cm3` (g/cm³), `solvent_molar_mass_g_mol` (g/mol) |

## Run

From the repository root:

```sh
python -m mixture_isotherms.calculators.okazaki --states examples/special/wet_carbon/states.csv --out uptake.csv
```

The output gives 0.1975 g/g (3.95 mol/kg) solvent and 0.178125 g/g water. Of the solvent, 0.1 g/g is on the dry surface, 0.05 g/g is on the wet surface and 0.0475 g/g is dissolved in the free liquid.

## Notes

A real prediction needs measured values for each data point: the pure solvent isotherm, the solvent isotherm from the liquid, the condensed volume, the wetted area fraction and the vapour–liquid equilibrium. See [solvent and water vapour on activated carbon](../../../docs/models/wet-carbon.md) for the columns and the equations.
