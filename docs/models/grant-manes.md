# Grant–Manes adsorption potential for vapour mixtures

The Grant–Manes method predicts individual uptakes using a single characteristic curve for the adsorbent. At a given occupied volume, every vapour has the same adsorption potential per unit normal-boiling liquid molar volume. This condition gives the adsorbed mole fractions. The characteristic curve then gives the occupied volume, from which additivity of the component volumes gives the individual amounts. MPTA instead evaluates local fluid densities from an equation of state and a solid potential. [Grant & Manes (1966)](https://doi.org/10.1021/i160020a010) · [Reich, Chapter IV, equations 38–47](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download)

```bash
python -m mixture_isotherms.grant_manes examples/special/grant_manes/bpl_ethane_ethylene.json
```

Use the example JSON as the input specification. The Python API is `mixture_isotherms.grant_manes.predict(**state)`.

- Supply one common characteristic curve as pairs of increasing reduced potential (J/cm³) and nonincreasing filled volume (cm³/kg of adsorbent). Derive it from pure adsorption data with compatible adsorbed-volume conventions and check that the component curves superimpose.
- At each temperature, supply the pure saturation fugacity, each gas fugacity in the mixture and each partial pressure, all in bar. Gas fugacity and partial pressure have distinct roles. Also supply the normal-boiling liquid molar volume (cm³/mol), each critical temperature (K) and a table of saturation pressure (bar) versus saturated-liquid molar volume (cm³/mol).
- At the common reduced potential `u`, each mole fraction is `xᵢ = (fᵢ/fᵢ,sat) exp(u Vᵢ,nb / RT)`. The solver enforces `Σxᵢ = 1` and returns `qᵢ = xᵢ W(u)/ΣxⱼVⱼ(pⱼ/xⱼ)` in mol/kg. Tabular interpolation is linear. Active-component supercritical states, insufficient table coverage and unbracketed reduced potentials are refused. No saturation fugacity or high-pressure density is inferred from the two pure isotherms.

### Activated carbon example

The example uses Reich’s BPL carbon characteristic curve (equations 80–82, over 5–60 cal/cm³), normal-boiling molar volumes from Table 7 and the ethane/ethylene state from Table 14 at 212.7 K, 19.9 psia and 68.2 mol% ethane. The bundled gas and saturation fugacities and saturation-volume tables were computed with CoolProp 8.1.0 HEOS. For each pure fluid, evaluate the vapour fugacity at saturated vapour and the liquid molar volume at saturated liquid. For the binary gas, evaluate component fugacities in the gas phase at the stated temperature, pressure and gas composition. The example uses Grant–Manes’ pseudo-pressure volume convention (equation 45). Reich’s reported implementation used a different volume correlation and the BWR equation of state.

The calculated absolute ethane and ethylene uptakes are 5.2254 and 1.1445 mol/kg. To compare with the published Gibbs excess, subtract each bulk component concentration times the predicted occupied volume. The mixture molar density is 79.70 mol/m³ and the occupied volume is 349.31 cm³/kg. This gives excess uptakes of 5.206 and 1.136 mol/kg, compared with measured values of 5.270 and 1.405 mol/kg. The difference for ethylene is 0.269 mol/kg. This single example checks the calculation and illustrates the size of its error in one system. [Experimental Table 14 and characteristic curve](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download)
