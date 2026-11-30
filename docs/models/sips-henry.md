# Extended Sips–Henry for dry gases

`SipsHenry_dry` fits one Sips term and one linear term per gas at a single temperature. The Sips terms compete for sites; the linear terms retain each gas's pure-component coefficient. Dilipkumar et al. report the dry CO₂/N₂ case as the unit-modifier limit of their CALF-20 model and compare it with component-resolved adsorption at 40 and 60 °C (Fig. 2). [Mixture paper](https://doi.org/10.1016/j.ces.2025.121663) · [Pure-isotherm paper](https://doi.org/10.1021/acs.langmuir.5c00292)

For two dry gases, define `z_i = (b_i f_i)^s_i`. MixIsoBench evaluates

```text
q_i = Q_i z_i / (1 + z_1 + z_2) + K_i f_i .
```

The component fugacity `f_i` is in bar and the absolute loading `q_i` is in mol/kg of adsorbent. For ideal gases, fugacity equals partial pressure. The fitted quantities are site capacity `Q_i` (mol/kg), affinity `b_i` (bar⁻¹), positive dimensionless exponent `s_i` and a nonnegative linear coefficient `K_i` (mol/kg/bar). The linear term represents an additive uptake contribution. When `s_i < 1`, the complete isotherm need not have a finite initial slope. When both linear coefficients vanish, the expression reduces to the extended Sips equation.

Each component carries its own exponent inside the sum, as in Morales Ospino's Eq. 9. Other published Sips extensions place an exponent outside the sum. The CALF-20 authors identify unit modifiers for the dry pair. Their main Eq. 1 was unavailable for checking the placement of unequal exponents. The equation above therefore serves as an independently specified dry baseline. [Morales Ospino, Eq. 9](https://repositorio.ufc.br/bitstream/riufc/61232/1/2021_tese_ramospino.pdf) · [García et al., Eq. 13](https://doi.org/10.1021/la4004998)

The implementation independently fits each gas to its measured loadings and evaluates the binary denominator with those fitted parameters. For given affinity and exponent, nonnegative least squares determine the capacity and linear coefficient. At least four distinct positive fugacities are needed. An exactly linear curve cannot determine the parameters of the competing term. The original authors used approximately atmospheric pressures for the dry tests. Extending the unbounded linear term far past the measured pressure range requires independent data. Published CALF-20 coefficients and their temperature correlations are separate from the per-temperature fits supplied here.

As a pure-limit check, 16 open CO₂ markers from the authors' volumetric crystal isotherm at 40 °C (companion SI, Fig. S6d) were fitted after multiplication by the particle's 0.946 MOF mass fraction. At CO₂ partial pressures of 0.451, 0.428, 0.909 and 0.870 bar, the fit gives 2.79, 2.77, 3.18 and 3.15 mol/kg of particle. The independent particle runs at 39.62–40.1 °C give 2.79, 2.87, 3.15 and 3.25 mol/kg, respectively. This checks the unary limit, pressure and mass basis. The synthetic two-component test checks the competitive denominator. [Companion SI, Fig. S6d and Table S1](https://doi.org/10.1021/acs.langmuir.5c00292.s001)

## Humid mixtures

The original CALF-20 **wet** branch introduces empirical modifiers calibrated on binary water mixtures and tests the resulting ternary predictions. Supplying a water isotherm to the dry expression would omit those modifiers. The public paper summary identifies the dry limit but the available supporting tables report the experiments, not the wet coefficient functions in the main article. Numerical reproduction of that branch requires Eq. 1, its accompanying definitions, and Table 1. The dry workflow has its own identifier to keep these results distinct. [Article and SI](https://www.sciencedirect.com/science/article/abs/pii/S0009250925004865)

The independent 13X model using water **preloading** takes the amount of adsorbed water as an input to predict CO₂; it does not supply both component loadings from gas composition. The 13X flue-gas model that includes nitrogen enhancement and water-dependent affinity shielding was calibrated specifically to 13X. These two records have different inputs and neither supplies the missing CALF-20 wet modifiers. [Preloaded water on 13X](https://doi.org/10.1021/acs.iecr.6c01757) · [Purdue's 13X model](https://doi.org/10.1021/acs.jpcc.8b02071)
