# BPL activated carbon: temperature-dependent multispace model

Jensen, Seaton, Gusev and O’Brien fitted pure methane and ethane on BPL activated carbon at 308.15, 333.15 and 373.15 K. Their model uses two adsorption spaces and a near-wall volume fraction of 0.2 for this material. This example uses the published temperature law to reproduce the published pure-loading and selectivity curves.

## Source

[Jensen et al. (1997)](https://doi.org/10.1021/la951510n): the temperature coefficients in the captions to Figures 3 and 4, and the solid model curves of Figures 3 to 6.

The CSVs give independent readings of the published **solid model curves** at 5 and 15 bar. Open symbols in the figures give the experimental data. The readings are suitable to check the calculation. Keep them separate from experimental validation data.

## Files

| File | Contents | Columns and units |
| --- | --- | --- |
| `published-coefficients.csv` | Temperature coefficients of methane and ethane, with their published signs (captions to Figures 3 and 4) | `component`, `K0_I_printed_mol_kg_bar` and `K0_II_printed_mol_kg_bar` (Henry prefactors of space I near the wall and space II, mol/(kg bar)), `epsilon_I_printed_J_mol` and `epsilon_II_printed_J_mol` (energies of the two spaces, J/mol), `c_mol_kg` (capacity intercept, mol/kg), `d_mol_kg_K` (capacity slope, mol/(kg K)), `b_mol_kg_bar` (compression slope, mol/(kg bar)), `figure` |
| `unary-curve-readback.csv` | Pure-component loading, 12 readings (Figures 3 and 4) | `material`, `component`, `T_K` (K), `P_bar_abs` (bar), `published_curve_q_mol_kg` (mol/kg), `figure` |
| `mixture-curve-readback.csv` | Ethane/methane selectivity, `(q_ethane/q_methane)/(y_ethane/y_methane)`, 12 readings (Figures 5 and 6) | `material`, `T_K` (K), `P_bar_abs` (bar), `y_ethane`, `published_curve_S_ethane_methane`, `figure` |
| `check.py` | Compares the model with the 24 readings | |

The plotted axes are linear. Values were read at the centres of the solid lines at each pressure. A conservative graphical reading tolerance is 0.05 mol/kg for the pure-component loading and 0.06 for the selectivity. These tolerances describe the reading of the figures. Experimental uncertainties are a separate quantity.

## Run

After you install MixIsoBench, run from the repository root:

```sh
python examples/special/msam/check.py
```

The script prints the largest difference for the pure-component loadings and for the selectivities. It stops with an error if a difference is larger than the reading tolerance.

## Notes

**Your own data.** For a new dataset, `MSAM_Jensen` fits the two pure-component isotherms independently at each temperature. Supply the wall-volume fraction of the adsorbent with the workflow input `wall_fraction`. The original work used binary measurements to find this fraction for BPL carbon. If you use binary data to find it for another adsorbent, keep independent mixture data for the evaluation. This example uses the published temperature law directly.

**Henry coefficient signs.** The printed captions give negative pre-exponential factors and positive energies. Substitution into equations 17 and 18 gives negative Henry coefficients. With the prefactor magnitudes positive and the energies treated as adsorption-energy magnitudes, `K(T) = |K0| exp(|epsilon| / (R_gas T))`, the 12 pure-component loadings agree with the curves to within 0.04 mol/kg. This reconstruction follows the curves. No author correction was established.

**Pressure integration.** Equation 14 accumulates the reduced spreading pressure of space II while the occupancy of space I changes. Along an isotherm at fixed gas composition, the pure reference pressure of component *i* is `u_i = y_i P / x_i`, where `x_i` is its mole fraction in space II. Differentiation of equation 14 gives `dΠ = q_i⁰ d ln u_i`. Together with equation 7 this gives

    dx_i / d ln P = x_i (1 − q_total / q_i⁰)
    1 / q_total = Σ_j x_j / q_j⁰

At each pressure, space I gives both its occupancy and the effective Henry coefficients of space II (equations 10–13). The common occupancy factor cancels from the composition equation and multiplies the final loading in space II. As the pressure goes to zero, the mole fractions in space II are proportional to `y_i sqrt(K_i,II)`. The solution of the composition equation with the reconstructed coefficients gives all 12 published selectivities within 0.04 of the curve readings. For example, the calculated ethane/methane selectivity at 308.15 K, 5 bar and 52 mol% ethane is 6.60.
