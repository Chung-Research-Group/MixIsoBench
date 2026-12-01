# OFAST for flexible frameworks

In a breathing framework the same gas mixture can load the narrow- and large-pore phases differently. OFAST solves the mixture equilibrium in each candidate phase and selects the phase with the lowest osmotic potential. The calculator uses IAST inside each phase. The 1977 vacancy-solution workflow `Osmotic_BSY` describes a different physical system. [Coudert et al., 2009](https://doi.org/10.1021/ja904123f) · [Coudert, 2010](https://doi.org/10.1039/C003434G)

## Inputs and outputs

For each phase, supply an empty-host Helmholtz energy relative to a common reference (kJ/mol of unit cells), a relative cell volume (Å³/cell), and a pure Langmuir capacity and Henry slope for **each** gas at the requested temperature. Use cells with the same amount of dry framework throughout. The two phases of a binary calculation require four pure branches. A stepped unary isotherm can constrain a free-energy difference if the transition pressure and both branches are known. Hysteresis makes the equilibrium transition pressure harder to establish.

`mixture_isotherms.ofast.equilibrium(phases, temperature_K, pressure_bar, y1)` returns component loadings (molecules/cell) and osmotic energies for every phase, plus all phases attaining the minimum within numerical tolerance. The gas is ideal. At fixed gas composition the adsorption part of the osmotic potential equals minus RT times the reduced IAST spreading pressure. Relative empty-host energy and pressure–volume work complete the potential. Equal minima permit coexistence. The phase fractions, metastable adsorption/desorption paths and switching rates require other information.

## MIL-53(Al), CO₂/CH₄ at 304 K

Run `python examples/special/ofast/mil53.py` after installing MixIsoBench. The example uses the four Henry slopes and capacities in [Table 1S](https://doi.org/10.1021/ja904123f.s001) and the reported empty-host offset of 2.5 kJ/mol of cells. The reported K is the **initial slope**, so the Langmuir affinity is K divided by the capacity. The authors estimated the narrow-pore CH₄ branch because methane did not induce breathing at 304 K.

The example reports two volume assumptions. The first omits relative pressure–volume work. The second uses ΔV = −504 Å³/cell as a sensitivity check from an independent compression study (approximately 1424 to 920 Å³/cell). These volumes were measured or inferred under different mechanical conditions from the 2009 adsorption calculation. [Mechanical compression study](https://doi.org/10.1039/C4CC03853C)

| CO₂ mole fraction | ΔV (Å³/cell) | Large to narrow (bar) | Narrow to large (bar) |
| ---: | ---: | ---: | ---: |
| 0.30 | 0 | 0.58 | 7.03 |
| 0.30 | −504 | 0.58 | 7.42 |
| 1.00 | 0 | 0.16 | 4.70 |
| 1.00 | −504 | 0.16 | 4.81 |

Figure 1 of the 2009 paper places the pure CO₂ transitions near 0.2 and 5 bar, and the upper transition near 8 bar at a CO₂ fraction of about 0.3. The minimum CO₂ mole fraction for breathing is 0.124 with ΔV = 0 and 0.119 with the independent compression estimate. Both round to the authors' value of 0.12. These two calculations probe the volume assumption. They do not quantify parameter uncertainty.

Phase selection affects component loadings even when both phases use the same mixing rule. At 3 bar and 50 mol% CO₂, both volume assumptions select the narrow phase. Its CH₄ loading is 0.070 molecules/cell, compared with 0.51 molecules/cell for IAST constrained to the large phase. These numbers compare two model predictions. The [subsequent mixture experiments](https://doi.org/10.1021/la203925y) provide a separate check of phase behavior and total uptake.
