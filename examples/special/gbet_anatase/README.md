# Anatase: O₂ and N₂ at 78.2 K

This example checks the binary gBET calculation (workflow `gBET_VLE`) at a gas-phase O₂ mole fraction of 0.502. It compares the result with the authors' model curves.

## Source

| Input | Source |
| --- | --- |
| Monolayer affinities, gas–vacancy parameters, N₂ capacity (0.128 mol/kg), O₂ and N₂ areas (0.175 and 0.1627 nm²) | [Hamid & Chen, Table S9](https://doi.org/10.1021/acs.langmuir.4c02579.s001) |
| Gas–gas interaction parameter (1.77) and mixed-gas dew-pressure correction (1.17) | [Hamid & Chen, original gBET study](https://doi.org/10.1021/acs.iecr.4c00666), [authors’ worked example, paragraphs 0078–0083](https://patents.google.com/patent/WO2026010844A1/en) |
| Physical dew pressure (about 0.410 bar), incipient liquid O₂ fraction (about 0.830) | [Hamid & Chen, Fig. 12, 78.20 K curves](https://doi.org/10.1021/acs.langmuir.4c02579) |
| Reference vacancy area (about 0.160 nm²) | Inferred from the six points on the two **fitted pure-component curves** in Fig. 11a. Table S9 does not specify this area. |
| `author_curves.csv` (solid gBET curves, Fig. 11d) and `experimental_symbols.csv` (two open experimental markers) | Graphical readings of [Hamid & Chen](https://doi.org/10.1021/acs.langmuir.4c02579) |

See also the [original SI algorithm](https://doi.org/10.1021/acs.iecr.4c00666.s001) and the [gBET calculation](../../../docs/models/gbet.md).

## Files

Component 1 is O₂ and component 2 is N₂.

| File | Contents | Columns and units |
| --- | --- | --- |
| `pure_1.csv` | O₂: four points on the fitted pure-component curve | `material`, `component`, `T_K` (K), `f_bar` (bar), `q_mol_kg` (mol/kg) |
| `pure_2.csv` | N₂: four points on the fitted pure-component curve | The same columns as `pure_1.csv` |
| `states.csv` | Three binary data points at 0.10, 0.20 and 0.30 bar | `material`, `state_id`, `T_K` (K), `P_bar_abs` (total pressure, bar), `y1` (gas-phase mole fraction of O₂) |
| `parameters.json` | The gBET input for `--gbet-input` | Vacancy capacity `capacity_phi_mol_kg` (mol/kg), `area_ratios`, monolayer affinities `affinity_bar_inv` (bar⁻¹), gas–vacancy parameters `tau_phi`, gas–gas parameter `tau12`; for each gas composition `y1`, the dew pressure `dew_pressure_bar` (bar), the incipient liquid mole fractions `liquid_mole_fractions` and the dew-pressure correction `eta` |
| `author_curves.csv` | Approximate readings of the authors' solid gBET curves at the three data points | `state_id`, `approx_q1_mol_kg`, `approx_q2_mol_kg` (mol/kg) |
| `experimental_symbols.csv` | The two open experimental markers, read at their own pressures | `component`, `T_K` (K), `y_O2`, `P_bar_approx` (bar), `q_mol_kg_approx` (mol/kg) |

The pure CSVs use the CLI field `f_bar` for the reported low-pressure pure-gas values. The mixed-gas gBET calculation uses total and partial pressures.

## Run

From the repository root:

```sh
mixisobench predict --workflow gBET_VLE --pure-1 examples/special/gbet_anatase/pure_1.csv --pure-2 examples/special/gbet_anatase/pure_2.csv --states examples/special/gbet_anatase/states.csv --gbet-input examples/special/gbet_anatase/parameters.json --output predictions.csv
```

Compare the loadings in `predictions.csv` with `author_curves.csv`.

## Notes

**Dew point.** The pressure, the incipient liquid composition and the temperature refer to the same dew-point calculation. The original study used Peng–Robinson with a fitted binary coefficient of −0.0153. The example supplies the dew-point result directly.

**Vacancy area.** To recover the vacancy area, hold the published monolayer affinities, interaction parameters, adsorbate areas and N₂ capacity fixed. For each unary point, use its saturation pressure and unary correction from Table S9 (O₂: 0.245 bar, 1.11; N₂: 1.102 bar, 1.21). Minimize the sum of squared differences in log loading over the six points below 0.001 bar in the two pure CSVs. The fitted vacancy area is 0.1596 nm². Divide each adsorbate area by this value to get its area ratio. Multiply the N₂ capacity by the N₂ area ratio to get the vacancy capacity. The two additional plotted points at 0.17 bar document the pure-pressure coverage. The binary curves did not enter the area calculation.

**Tolerance.** The numerical test allows 0.004 mol/kg for the reading of the lines and of the VLE diagram. This tolerance describes the graphical comparison only. The two experimental markers show the difference between an implementation of the authors' model and a reproduction of adsorption measurements. The authors fitted the binary interaction to measurements of this system. Thus these markers cannot show the predictive accuracy on a new adsorbent.
