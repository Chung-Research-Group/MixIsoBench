# Temperature-dependent multispace model on BPL activated carbon

Jensen, Seaton, Gusev and O’Brien fitted pure methane and ethane on BPL activated carbon at 308.15, 333.15 and 373.15 K. Their model uses two adsorption spaces and a near-wall volume fraction of 0.2 for this material. [Jensen et al. (1997)](https://doi.org/10.1021/la951510n)

For a new dataset, `MSAM_Jensen` fits the two pure isotherms independently at each temperature. Supply the adsorbent's wall-volume fraction with the workflow input `wall_fraction`. The original work used binary measurements to establish this fraction for BPL carbon. If binary data are used to determine it for another adsorbent, reserve independent mixture data for evaluation. The example below uses the published temperature law directly.

The CSVs give independent readings of the published **solid model curves** at 5 and 15 bar. Open symbols in the figures give the experimental data. The readings are suitable for checking the calculation and should be kept separate from experimental validation data.

| File | Quantity | Source |
|---|---|---|
| `published-coefficients.csv` | Temperature coefficients, with their published signs | Captions to Figures 3 and 4 |
| `unary-curve-readback.csv` | Pure component loading (mol/kg) | Figures 3 and 4 |
| `mixture-curve-readback.csv` | Ethane/methane selectivity, `(q_ethane/q_methane)/(y_ethane/y_methane)` | Figures 5 and 6 |

The plotted axes are linear. Values were read at the centres of the solid lines at each pressure. A conservative graphical reading tolerance is 0.05 mol/kg for pure loading and 0.06 for selectivity. These tolerances describe reading the figures. Experimental uncertainties are a separate quantity.

Run the curve comparison after installing MixIsoBench:

    python examples/special/msam/check.py

**Henry coefficient signs.** The printed captions give negative pre-exponential factors and positive energies. Substitution into equations 17 and 18 gives negative Henry coefficients. With the prefactor magnitudes positive and the energies treated as adsorption-energy magnitudes, `K(T) = |K0| exp(|epsilon| / (R_gas T))`, the 12 pure loadings agree with the curves to within 0.04 mol/kg. This reconstruction follows the curves. No author correction was established.

**Pressure integration.** Equation 14 accumulates the reduced spreading pressure of space II while the occupancy of space I changes. Along an isotherm at fixed gas composition, the pure reference pressure of component *i* is `u_i = y_i P / x_i`, where `x_i` is its mole fraction in space II. Differentiating equation 14 gives `dΠ = q_i⁰ d ln u_i`. Together with equation 7 this gives

    dx_i / d ln P = x_i (1 − q_total / q_i⁰)
    1 / q_total = Σ_j x_j / q_j⁰

At each pressure, space I supplies both its occupancy and the effective Henry coefficients of space II (equations 10–13). The common occupancy factor cancels from the composition equation and multiplies the final loading in space II. As pressure tends to zero, the mole fractions in space II are proportional to `y_i sqrt(K_i,II)`. Solving the composition equation with the reconstructed coefficients gives all 12 published selectivities within 0.04 of the curve readings. For example, the calculated ethane/methane selectivity at 308.15 K, 5 bar and 52 mol% ethane is 6.60.
