# Extended Sips–Henry for dry gases

This note covers the workflow `SipsHenry_dry`. It fits one Sips term and one linear term per gas at a single temperature. The Sips terms compete for sites. The linear terms keep the pure-component coefficient of each gas. Dilipkumar et al. give the dry CO₂/N₂ case as the unit-modifier limit of their CALF-20 model. They compare it with component-resolved adsorption at 40 and 60 °C (Fig. 2). [Mixture paper](https://doi.org/10.1016/j.ces.2025.121663) · [Pure-component isotherm paper](https://doi.org/10.1021/acs.langmuir.5c00292)

## Equations

For two dry gases, define `z_i = (b_i f_i)^s_i`. MixIsoBench calculates

```text
q_i = Q_i z_i / (1 + z_1 + z_2) + K_i f_i .
```

The linear term is an additive uptake contribution. When the two linear coefficients are zero, the expression becomes the extended Sips equation.

Each component has its own exponent inside the sum, as in Eq. 9 of Morales Ospino. Other published Sips extensions put an exponent outside the sum. [Morales Ospino, Eq. 9](https://repositorio.ufc.br/bitstream/riufc/61232/1/2021_tese_ramospino.pdf) · [García et al., Eq. 13](https://doi.org/10.1021/la4004998)

## Inputs

The component fugacity `f_i` is in bar and the absolute loading `q_i` is in mol/kg of adsorbent. For ideal gases, the fugacity is equal to the partial pressure. The fitted quantities are:

- the site capacity `Q_i` (mol/kg),
- the affinity `b_i` (bar⁻¹),
- the positive dimensionless exponent `s_i`,
- the nonnegative linear coefficient `K_i` (mol/kg/bar).

The implementation fits each gas independently to its measured loadings. It then calculates the binary denominator with those fitted parameters. For a given affinity and exponent, nonnegative least squares give the capacity and the linear coefficient. The fit needs at least four different positive fugacities.

## Checks against the source

The pure-limit check uses 16 open CO₂ markers from the volumetric crystal isotherm of the authors at 40 °C (companion SI, Fig. S6d). The markers were multiplied by the MOF mass fraction of the particle, 0.946, before the fit. At CO₂ partial pressures of 0.451, 0.428, 0.909 and 0.870 bar, the fit gives 2.79, 2.77, 3.18 and 3.15 mol/kg of particle. The independent particle runs at 39.62–40.1 °C give 2.79, 2.87, 3.15 and 3.25 mol/kg. This checks the unary limit, the pressure and the mass basis. The synthetic two-component test checks the competitive denominator. [Companion SI, Fig. S6d and Table S1](https://doi.org/10.1021/acs.langmuir.5c00292.s001)

## Limits

- The CALF-20 authors give unit modifiers for the dry pair. Their main Eq. 1 was not available to check the position of unequal exponents. Thus the equation above is an independently specified dry baseline.
- When `s_i < 1`, the complete isotherm can have no finite initial slope.
- An exactly linear curve cannot determine the parameters of the competing term.
- The original authors used approximately atmospheric pressures for the dry tests. An extrapolation of the unbounded linear term far past the measured pressure range needs independent data.
- The published CALF-20 coefficients and their temperature correlations are different from the per-temperature fits of this workflow.

### Humid mixtures

The original CALF-20 **wet** branch adds empirical modifiers. The authors calibrated them on binary water mixtures and tested the resulting ternary predictions. If you supply a water isotherm to the dry expression, these modifiers are missing. The public paper summary identifies the dry limit. The available supporting tables give the experiments, but not the wet coefficient functions of the main article. A numerical reproduction of the wet branch needs Eq. 1, its definitions and Table 1. The dry workflow has its own identifier to keep these results separate. [Article and SI](https://www.sciencedirect.com/science/article/abs/pii/S0009250925004865)

The independent 13X model with water **preloading** takes the amount of adsorbed water as an input and predicts CO₂. It does not give both component loadings from the gas composition. The 13X flue-gas model with nitrogen enhancement and water-dependent affinity shielding was calibrated only for 13X. These two records have different inputs, and neither gives the missing CALF-20 wet modifiers. [Preloaded water on 13X](https://doi.org/10.1021/acs.iecr.6c01757) · [Purdue's 13X model](https://doi.org/10.1021/acs.jpcc.8b02071)
