# Grant–Manes adsorption potential for vapour mixtures

This note covers the specialist calculator `mixture_isotherms.calculators.grant_manes`. It is not a workflow in the library, because it needs saturation fugacities, liquid molar volumes and a characteristic curve that two pure-component isotherms do not give. The Grant–Manes method predicts the individual uptakes from a single characteristic curve of the adsorbent. [Grant & Manes (1966)](https://doi.org/10.1021/i160020a010) · [Reich, Chapter IV, equations 38–47](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download)

## Equations

At a given occupied volume, each vapour has the same adsorption potential per unit normal-boiling liquid molar volume. This condition gives the adsorbed mole fractions. The characteristic curve then gives the occupied volume. The additivity of the component volumes then gives the individual amounts. MPTA, by contrast, calculates local fluid densities from an equation of state and a solid potential.

At the common reduced potential `u`, each mole fraction is `xᵢ = (fᵢ/fᵢ,sat) exp(u Vᵢ,nb / RT)`. The solver enforces `Σxᵢ = 1` and returns `qᵢ = xᵢ W(u)/ΣxⱼVⱼ(pⱼ/xⱼ)` in mol/kg.

## Inputs

```bash
python -m mixture_isotherms.calculators.grant_manes examples/special/grant_manes/bpl_ethane_ethylene.json
```

Use the example JSON as the input specification. The Python API is `mixture_isotherms.calculators.grant_manes.predict(**state)`.

- Supply one common characteristic curve as pairs of increasing reduced potential (J/cm³) and nonincreasing filled volume (cm³/kg of adsorbent). Derive it from pure adsorption data with compatible conventions for the adsorbed volume. Make sure that the component curves superimpose.
- At each temperature, supply the pure saturation fugacity, each gas fugacity in the mixture and each partial pressure, all in bar. Gas fugacity and partial pressure have different roles. Also supply the normal-boiling liquid molar volume (cm³/mol), each critical temperature (K) and a table of saturation pressure (bar) against saturated-liquid molar volume (cm³/mol).
- Tabular interpolation is linear.

## Checks against the source

The example uses Reich's BPL carbon characteristic curve (equations 80–82, over 5–60 cal/cm³), the normal-boiling molar volumes of Table 7 and the ethane/ethylene data point of Table 14 at 212.7 K, 19.9 psia and 68.2 mol% ethane. The gas fugacities, the saturation fugacities and the saturation-volume tables of the example come from CoolProp 8.1.0 HEOS:

- For each pure fluid, the vapour fugacity at saturated vapour and the liquid molar volume at saturated liquid.
- For the binary gas, the component fugacities in the gas phase at the stated temperature, pressure and gas composition.

The example uses the pseudo-pressure volume convention of Grant and Manes (equation 45). Reich's implementation used a different volume correlation and the BWR equation of state.

The calculated absolute ethane and ethylene uptakes are 5.2254 and 1.1445 mol/kg. For a comparison with the published Gibbs excess, subtract each bulk component concentration times the predicted occupied volume. The mixture molar density is 79.70 mol/m³ and the occupied volume is 349.31 cm³/kg. This gives excess uptakes of 5.206 and 1.136 mol/kg. The measured values are 5.270 and 1.405 mol/kg. The difference for ethylene is 0.269 mol/kg. [Experimental Table 14 and characteristic curve](https://repository.gatech.edu/bitstreams/98103fc8-9dea-4f09-9930-3b116dbf6221/download)

## Limits

- The solver refuses supercritical states of an active component, insufficient table coverage and reduced potentials that it cannot bracket.
- The calculator does not infer a saturation fugacity or a high-pressure density from the two pure-component isotherms.
- The single example checks the calculation and shows the size of its error in one system only.
