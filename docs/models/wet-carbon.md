# Solvent and water vapour on activated carbon

Okazaki, Tamon and Toei divide the carbon surface into dry pores and pores containing capillary liquid. Solvent adsorbs on the dry area, dissolves in the condensate, and adsorbs from that liquid onto the wet area. Water occupies the remaining condensed volume. Their measurements cover methanol, acetone, benzene and toluene with water on two activated carbons at 30 °C. [Original article, Eqs. 1–8](https://doi.org/10.1252/jcej.11.209)

The specialist calculator returns both loadings for a specified capillary state. Each CSV row uses independent values from the vapour isotherm, the liquid-phase adsorption experiment, vapour–liquid equilibrium, and the appropriate pore-filling branch. These measurements determine the prediction. The ordinary two-unary workbench cannot obtain them by fitting two pure gases.

```console
python -m mixture_isotherms.okazaki --states wet-carbon.csv --out uptake.csv
```

| CSV input | Meaning |
|---|---|
| `state_id`, `branch` | State label and preparation history (`adsorption` or `desorption`). The caller supplies branch-specific pore measurements. Optional columns such as temperature, both partial pressures, carbon and solvent are copied to the output. |
| `pure_solvent_g_g` | Solvent uptake on dry carbon in g/g at the specified solvent partial pressure and temperature. |
| `liquid_isotherm_g_g` | Solvent adsorption from a bulk liquid of the condensate composition, in g/g, referred to the entire surface. |
| `condensed_volume_cm3_g`, `wet_area_fraction` | Condensed pore volume in cm³/g of dry carbon and fraction of surface wetted. |
| `liquid_solvent_volume_fraction` | Solvent **volume fraction** of the free liquid calculated from its equilibrium composition. |
| `solvent_density_g_cm3`, `water_density_g_cm3`, `solvent_molar_mass_g_mol` | Pure liquid densities at the state temperature, in g/cm³, and solvent molar mass in g/mol. |

Let `a` denote the fraction of area wetted, `V` the condensate volume and `w` its solvent volume fraction. Equations 1–5 give the mass of solvent and water per gram of carbon.

```text
dry solvent       = (1 − a) q_pure
wet-surface solute = a q_liquid
free liquid volume = V − wet-surface solute / ρ_solvent
dissolved solvent  = ρ_solvent w × free liquid volume
total solvent      = dry solvent + wet-surface solute + dissolved solvent
water              = ρ_water (1 − w) × free liquid volume
```

Output includes the three solvent contributions and both total loadings in g/g and mol/kg. Under dry conditions the solvent recovers its pure vapour isotherm. At saturation all pores are wet and the dry-surface contribution vanishes, the limit used in Section 3.3 of the paper. The regression tests check both limits and conservation of liquid volume. They do not establish a numerical reconstruction of the four solvent data sets.

For the pore construction, `kelvin_radius_nm` evaluates the cylindrical Kelvin radius of Eqs. 6 and 8 from relative pressure, temperature, surface tension, liquid molar volume and contact-angle cosine. For water alone use `p_water / p_sat,water`. For a water-soluble solvent the authors use the ratio of the **sum of the two vapour partial pressures** to the bulk VLE saturation pressure at the same vapour composition, and the mixture liquid properties. A carrier gas contributes to neither pressure. The measured water desorption branch relates this radius to cumulative filled volume. For an insoluble solvent, water's own adsorption or desorption branch gives the condensed volume at its partial pressure. The desorption pore distribution then relates that volume to surface area. Python function `wet_area_fraction` implements the cylindrical area sum of Eq. 7 on supplied radius bins, normalized by the entire pore area. Within a partially filled bin it uses the bin's mean radius. The caller supplies a pore distribution covering the whole relevant pore volume. [Original article, Sections 1.2, 3.3 and Appendix](https://doi.org/10.1252/jcej.11.209)

The Python function `condensate_from_curves` implements this branch selection directly. Supply the measured water pore-filling branches as pairs of arrays (relative humidity, condensed volume) and the carbon's (filled volume, wet area fraction) curve. For a soluble solvent, also supply the VLE bubble pressure and the ratio `(σ V_m)_water / (σ V_m)_mixture`. At fixed temperature, equal Kelvin radii map the mixture relative pressure onto the water desorption curve. The returned `(volume, area)` are inputs to `loadings`. All interpolation stays inside the supplied measurements. Evaluating a new solvent still requires independent liquid-phase adsorption and VLE data.
