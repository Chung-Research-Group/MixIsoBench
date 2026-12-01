# Oxygen and nitrogen on anatase at 78.2 K

Component 1 is O₂. This example checks the binary gBET calculation at a gas-phase O₂ mole fraction of 0.502. The pressure, incipient liquid composition and temperature refer to the same dew-point calculation. The original study used Peng–Robinson with a fitted binary coefficient of −0.0153. The example supplies the dew-point result directly.

| Input | Source |
| --- | --- |
| Monolayer affinities, gas–vacancy parameters, N₂ capacity (0.128 mol/kg), O₂ and N₂ areas (0.175 and 0.1627 nm²) | [Hamid & Chen, Table S9](https://doi.org/10.1021/acs.langmuir.4c02579.s001) |
| Gas–gas interaction parameter (1.77) and mixed-gas dew-pressure correction (1.17) | [Hamid & Chen, original gBET study](https://doi.org/10.1021/acs.iecr.4c00666), [authors’ worked example, paragraphs 0078–0083](https://patents.google.com/patent/WO2026010844A1/en) |
| Physical dew pressure (about 0.410 bar), incipient liquid O₂ fraction (about 0.830) | [Hamid & Chen, Fig. 12, 78.20 K curves](https://doi.org/10.1021/acs.langmuir.4c02579) |
| Reference vacancy area (about 0.160 nm²) | Inferred from the six points on the two **pure fitted curves** in Fig. 11a. Table S9 does not specify this area. |

To recover the vacancy area, hold the published monolayer affinities, interaction parameters, adsorbate areas and N₂ capacity fixed. For each unary point use its saturation pressure and unary correction from Table S9 (O₂: 0.245 bar, 1.11; N₂: 1.102 bar, 1.21). Minimize the sum of squared differences in log loading over the six points below 0.001 bar in the two pure CSVs. The fitted vacancy area is 0.1596 nm². Divide each adsorbate area by this value for its area ratio. Multiply the N₂ capacity by the N₂ area ratio for the vacancy capacity. The two additional plotted points at 0.17 bar document pure-pressure coverage. The binary curves did not enter the area calculation. The pure CSVs use the CLI field `f_bar` for the reported low-pressure pure-gas values. The mixed-gas gBET calculation uses total and partial pressures.

`author_curves.csv` gives approximate readings of the authors’ solid gBET curves (Fig. 11d). The numerical test allows 0.004 mol/kg for reading the lines and the VLE diagram. This tolerance describes the graphical comparison only. The two open experimental markers in `experimental_symbols.csv` were read separately at their own pressures. They illustrate the distinction between implementing the authors’ model and reproducing adsorption measurements. The authors fitted the binary interaction to measurements from this system. These markers cannot establish predictive accuracy on a new adsorbent.

See the [original SI algorithm](https://doi.org/10.1021/acs.iecr.4c00666.s001) and the [gBET calculation](../../../docs/models/gbet.md).

From this directory, run

    mixisobench predict --workflow gBET_VLE --pure-1 pure_1.csv --pure-2 pure_2.csv --states states.csv --gbet-input parameters.json --output predictions.csv
