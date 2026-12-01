# Ethane and ethylene on BPL activated carbon at 212.7 K

This example runs the Grant–Manes calculator for one binary vapour state. The input file gives the characteristic curve of BPL carbon, the fluid properties of the two gases and the gas state at 19.9 psia and 68.2 mol% ethane.

| Input | Source |
| --- | --- |
| Characteristic curve (equations 80–82), normal-boiling molar volumes (Table 7), binary state (Table 14) | [Reich, Chapter IV](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download) |
| Gas and saturation fugacities, saturated-liquid volume tables | Calculated with CoolProp 8.1.0 HEOS |

From the repository root, run

    python -m mixture_isotherms.grant_manes examples/special/grant_manes/bpl_ethane_ethylene.json

The output gives the absolute ethane and ethylene uptakes, 5.2254 and 1.1445 mol/kg. See the [Grant–Manes calculation](../../../docs/models/grant-manes.md) for the input fields and the comparison with the measured excess uptakes.
