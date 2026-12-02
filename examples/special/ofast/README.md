# MIL-53(Al): OFAST for CO₂ and CH₄ at 304 K

In a breathing framework, the same gas mixture can load the narrow-pore and large-pore phases differently. OFAST solves the mixture equilibrium in each candidate phase and selects the phase with the lowest osmotic potential. The calculator `mixture_isotherms.calculators.ofast` uses IAST inside each phase. This example calculates the CO₂/CH₄-induced pore closure and reopening of MIL-53(Al) at 304 K. The 1977 vacancy-solution workflow `Osmotic_BSY` describes a different physical system.

## Source

- [Coudert et al., 2009](https://doi.org/10.1021/ja904123f) and [Coudert, 2010](https://doi.org/10.1039/C003434G): the OFAST method.
- [Table 1S](https://doi.org/10.1021/ja904123f.s001) of the 2009 paper: the four Henry slopes and capacities. The 2009 paper also gives the empty-host offset of 2.5 kJ/mol of cells.
- [Mechanical compression study](https://doi.org/10.1039/C4CC03853C): the cell volumes of the sensitivity check (approximately 1424 to 920 Å³/cell).

## Files

| File | Contents |
| --- | --- |
| `mil53.py` | The inputs and the calculation. For each phase (`lp` and `np`): the relative empty-host Helmholtz energy (kJ/mol of cells), the relative cell volume (Å³/cell), and the Langmuir capacity (molecules/cell) and Henry slope (molecules/(cell bar)) of CO₂ and CH₄. |

The reported K is the **initial slope**, so the Langmuir affinity is K divided by the capacity. The authors estimated the narrow-pore CH₄ branch because methane did not induce breathing at 304 K.

## Run

After you install MixIsoBench, run from the repository root:

```sh
python examples/special/ofast/mil53.py
```

The script reports two volume assumptions. The first omits the relative pressure–volume work. The second uses ΔV = −504 Å³/cell from the independent compression study as a sensitivity check. These volumes were measured or inferred under mechanical conditions that are different from those of the 2009 adsorption calculation.

| CO₂ mole fraction | ΔV (Å³/cell) | Large to narrow (bar) | Narrow to large (bar) |
| ---: | ---: | ---: | ---: |
| 0.30 | 0 | 0.58 | 7.03 |
| 0.30 | −504 | 0.58 | 7.42 |
| 1.00 | 0 | 0.16 | 4.70 |
| 1.00 | −504 | 0.16 | 4.81 |

Figure 1 of the 2009 paper places the pure CO₂ transitions near 0.2 and 5 bar, and the upper transition near 8 bar at a CO₂ fraction of about 0.3. The minimum CO₂ mole fraction for breathing is 0.124 with ΔV = 0 and 0.119 with the independent compression estimate. Both round to the authors' value of 0.12. These two calculations probe the volume assumption. They do not quantify the parameter uncertainty.

## Notes

**Inputs for your own framework.** For each phase, supply an empty-host Helmholtz energy relative to a common reference (kJ/mol of unit cells), a relative cell volume (Å³/cell), and a pure Langmuir capacity and Henry slope for **each** gas at the requested temperature. Use cells with the same amount of dry framework in all phases. The two phases of a binary calculation need four pure branches. A stepped unary isotherm can constrain a free-energy difference if the transition pressure and both branches are known. Hysteresis makes the equilibrium transition pressure more difficult to find.

**Outputs.** `mixture_isotherms.calculators.ofast.equilibrium(phases, temperature_K, pressure_bar, y1)` returns the component loadings (molecules/cell) and the osmotic energies of each phase, and all phases that reach the minimum within the numerical tolerance. The gas is ideal. At fixed gas composition, the adsorption part of the osmotic potential is equal to minus RT times the reduced IAST spreading pressure. The relative empty-host energy and the pressure–volume work complete the potential. Equal minima permit coexistence. The phase fractions, the metastable adsorption and desorption paths and the switching rates need other information.

**Phase selection.** Phase selection changes the component loadings even when both phases use the same mixture model. At 3 bar and 50 mol% CO₂, both volume assumptions select the narrow phase. Its CH₄ loading is 0.070 molecules/cell, compared with 0.51 molecules/cell for IAST constrained to the large phase. These numbers compare two model predictions. The [subsequent mixture experiments](https://doi.org/10.1021/la203925y) give a separate check of the phase behavior and the total uptake.
