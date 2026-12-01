# Zeolite 13X: CO₂ with an initial water loading

This example runs the prehydrated 13X correlation (`mixture_isotherms.calculators.prehydrated_13x`) at a measured condition of the authors.

## Source

[Article and supporting AIF files](https://doi.org/10.1021/acs.iecr.6c01757). The measured points below come from the AIF files of the authors. See also the [prehydrated 13X correlation](../../../docs/models/prehydrated-13x.md).

## Files

The folder has no data file. The command takes three inputs:

| Input | Unit |
| --- | --- |
| `--temperature-K` | K |
| `--co2-partial-pressure-bar` | bar |
| `--initial-water-fraction` | The initial adsorbed water loading divided by the saturation water loading. Relative humidity cannot replace this fraction. |

## Run

From the repository root:

```sh
python -m mixture_isotherms.calculators.prehydrated_13x --temperature-K 343.15 --co2-partial-pressure-bar 0.1 --initial-water-fraction 0.165
```

The output is 0.9711 mol/kg. The authors measured 0.97245 mol/kg.

To calculate a different row of the table, change the three input values in the command.

| T (K) | CO₂ partial pressure (bar) | Initial water fraction | Measured CO₂ (mol/kg) |
| --- | --- | --- | --- |
| 323.15 | 0.1 | 0.166 | 1.4158 |
| 323.15 | 0.1 | 0.332 | 0.8207 |
| 343.15 | 0.1 | 0.165 | 0.97245 |
| 343.15 | 0.1 | 0.391 | 0.4243 |
| 363.15 | 0.105 | 0.162 | 0.5906 |
| 363.15 | 0.105 | 0.415 | 0.2763 |

## Notes

The table gives the measured points of `tests/test_prehydrated_13x.py`. These points contributed to the fit of the correlation. Thus they check the calculation and do not show the accuracy of a prediction.
