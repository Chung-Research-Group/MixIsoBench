# Solvent and water vapour on activated carbon

This note covers the specialist calculator `mixture_isotherms.calculators.okazaki`. It is not a workflow in the library. It returns the solvent and water loadings for a specified capillary state. Each state needs independent values from the vapour isotherm, a liquid-phase adsorption experiment, vapour–liquid equilibrium and the applicable pore-filling branch. These measurements determine the prediction. The workbench, which fits two pure gases, cannot get them. [Original article, Eqs. 1–8](https://doi.org/10.1252/jcej.11.209)

## Equations

Okazaki, Tamon and Toei divide the carbon surface into dry pores and pores that contain capillary liquid. The solvent adsorbs on the dry area, dissolves in the condensate and adsorbs from that liquid onto the wet area. Water occupies the remaining condensed volume.

Let `a` be the fraction of area wetted, `V` the condensate volume and `w` its solvent volume fraction. Equations 1–5 give the mass of solvent and water per gram of carbon.

```text
dry solvent       = (1 − a) q_pure
wet-surface solute = a q_liquid
free liquid volume = V − wet-surface solute / ρ_solvent
dissolved solvent  = ρ_solvent w × free liquid volume
total solvent      = dry solvent + wet-surface solute + dissolved solvent
water              = ρ_water (1 − w) × free liquid volume
```

For the pore construction, `kelvin_radius_nm` calculates the cylindrical Kelvin radius of Eqs. 6 and 8 from the relative pressure, temperature, surface tension, liquid molar volume and contact-angle cosine. The Python function `wet_area_fraction` implements the cylindrical area sum of Eq. 7 on supplied radius bins, normalized by the entire pore area. In a partially filled bin it uses the mean radius of the bin. [Original article, Sections 1.2, 3.3 and Appendix](https://doi.org/10.1252/jcej.11.209)

## Inputs

```console
python -m mixture_isotherms.calculators.okazaki --states wet-carbon.csv --out uptake.csv
```

| CSV input | Meaning |
|---|---|
| `state_id`, `branch` | State label and preparation history (`adsorption` or `desorption`). The caller supplies branch-specific pore measurements. Optional columns such as temperature, both partial pressures, carbon and solvent are copied to the output. |
| `pure_solvent_g_g` | Solvent uptake on dry carbon in g/g at the specified solvent partial pressure and temperature. |
| `liquid_isotherm_g_g` | Solvent adsorption from a bulk liquid of the condensate composition, in g/g, referred to the entire surface. |
| `condensed_volume_cm3_g`, `wet_area_fraction` | Condensed pore volume in cm³/g of dry carbon and fraction of surface wetted. |
| `liquid_solvent_volume_fraction` | Solvent **volume fraction** of the free liquid calculated from its equilibrium composition. |
| `solvent_density_g_cm3`, `water_density_g_cm3`, `solvent_molar_mass_g_mol` | Pure liquid densities at the state temperature, in g/cm³, and solvent molar mass in g/mol. |

The output gives the three solvent contributions and the two total loadings in g/g and mol/kg.

The condensed volume and the wet area come from the pore construction:

- For water alone, use `p_water / p_sat,water` as the relative pressure.
- For a water-soluble solvent, the authors use the ratio of the **sum of the two vapour partial pressures** to the bulk VLE saturation pressure at the same vapour composition, and the properties of the mixture liquid. A carrier gas contributes to neither pressure.
- The measured water desorption branch relates the Kelvin radius to the cumulative filled volume.
- For an insoluble solvent, the adsorption or desorption branch of water gives the condensed volume at the water partial pressure. The desorption pore distribution then relates that volume to the surface area.
- The caller supplies a pore distribution that covers the whole relevant pore volume.

The Python function `condensate_from_curves` implements this branch selection directly. Supply the measured water pore-filling branches as pairs of arrays (relative humidity, condensed volume) and the (filled volume, wet area fraction) curve of the carbon. For a soluble solvent, also supply the VLE bubble pressure and the ratio `(σ V_m)_water / (σ V_m)_mixture`. At fixed temperature, equal Kelvin radii map the mixture relative pressure onto the water desorption curve. The returned `(volume, area)` are the inputs to `loadings`.

## Checks against the source

The measurements of the paper cover methanol, acetone, benzene and toluene with water on two activated carbons at 30 °C. Under dry conditions the solvent recovers its pure-component vapour isotherm. At saturation all pores are wet and the dry-surface contribution is zero; Section 3.3 of the paper uses this limit. The regression tests check the two limits and the conservation of liquid volume.

## Limits

- The tests do not give a numerical reconstruction of the four solvent data sets.
- All interpolation stays inside the supplied measurements.
- The calculation of a new solvent needs independent liquid-phase adsorption and VLE data.
