# BPL activated carbon: ethane and ethylene at 212.7 K

This example runs the Grant–Manes calculator (`mixture_isotherms.calculators.grant_manes`) for one binary vapour data point at 19.9 psia and 68.2 mol% ethane. The calculator uses the adsorption potential with one characteristic curve of the adsorbent.

## Source

| Input | Source |
| --- | --- |
| Characteristic curve (equations 80–82), normal-boiling molar volumes (Table 7), binary data point (Table 14) | [Reich, Chapter IV](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download) |
| Gas and saturation fugacities, saturated-liquid volume tables | Calculated with CoolProp 8.1.0 HEOS |

The method is from [Grant & Manes (1966)](https://doi.org/10.1021/i160020a010).

## Files

| File | Contents |
| --- | --- |
| `bpl_ethane_ethylene.json` | The input of the calculator: `temperature_K` (K); `characteristic_curve` as pairs of reduced potential (J/cm³) and filled volume (cm³/kg of adsorbent); and for each gas `name`, `critical_temperature_K` (K), `normal_boiling_volume_cm3_mol` (cm³/mol), `saturation_fugacity_bar`, `gas_partial_pressure_bar` and `gas_fugacity_bar` (bar), and `saturated_volume_table` as pairs of saturation pressure (bar) and saturated-liquid molar volume (cm³/mol) |

The [Grant–Manes calculation](../../../docs/models/grant-manes.md) gives the input fields in full.

## Run

From the repository root:

```sh
python -m mixture_isotherms.calculators.grant_manes examples/special/grant_manes/bpl_ethane_ethylene.json
```

The output gives the absolute ethane and ethylene uptakes, 5.2254 and 1.1445 mol/kg. The [Grant–Manes calculation](../../../docs/models/grant-manes.md) compares them with the measured excess uptakes.
