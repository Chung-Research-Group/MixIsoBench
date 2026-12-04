# CAMT and VSM–aNRTL

This note covers three workflows: `CAMT_GM` and `CAMT_AM` (co-adsorption mean-field theory) and `VSM_aNRTL` (vacancy solution model with adsorption NRTL activities). They calculate the component loadings from pure-component isotherms. Their additional inputs and their definitions of coverage are different.

## Equations

### Co-adsorption mean-field theory

Kundu, Sillar and Sauer represent the solid by a lattice of shared sites. At fixed temperature, the site capacity in mol/kg sets the two fractional coverages. Equation 24 fits an affinity and a lateral attraction for each gas. For unlike molecules, `CAMT_GM` uses the geometric mean of the two lateral attractions (Eq. 26). `CAMT_AM` uses the unscaled arithmetic mean (Eq. 25). Only this estimate of the unlike lateral interaction is different: the two workflows use identical pure-component fits. [Kundu et al., 2020](https://doi.org/10.1039/C9SC03008E)

The optional `anisotropy` factor of `CAMT_GM` represents independently obtained information on adjacent molecules in the adsorbed mixture (Eqs. 28–30). The default is 1.

### Vacancy solution model with adsorption NRTL activities

Santos et al. treat vacancies as a third species and calculate their activity coefficient together with those of the two adsorbates. The adsorbate–adsorbate interaction follows from the difference of the two gas–vacancy interactions in Eq. 29. The coefficient that Eq. 12 calls b has the units of a Henry slope, because the prefactor is Q/b. [Santos et al., 2024](https://doi.org/10.1016/j.seppur.2024.127000)

`Prediction("VSM_aNRTL", parameters, fit_ranges_bar)` evaluates Eqs. 17 and 24–29 for a specified pair of parameter triples. The mixture saturation capacity is the vacancy-free mole-fraction average of the two pure capacities (Reinehr Eq. 2.79). The implementation uses the temperature dependence of Eq. 7 of the journal article and the exponential of the surface work in Eq. 28. These are different from Eqs. 2.42 and 4.25 of the thesis of the coauthor. [Journal equations](https://doi.org/10.1016/j.seppur.2024.127000) and [Reinehr thesis](https://tede.unioeste.br/handle/tede/8496)

## Inputs

### Co-adsorption mean-field theory

Supply two unary datasets to `camt.train(pure, site_capacity=...)`. In the workbench, enter the shared site capacity in mol/kg in step 2 (Models), under **Extra inputs for some workflows**. In the CLI, use `--site-capacity`. The supplied capacity must use the same adsorbent mass basis as the pure-component loadings. It can come from a measured site count for a material where a molecule occupies one site. Both gas fugacities are in bar and the output loadings are in mol/kg.

### Vacancy solution model with adsorption NRTL activities

At one temperature, each unary isotherm gives a capacity Q, a Henry coefficient H and a dimensionless vacancy–gas interaction τ_vi. Fugacities are in bar, Q in mol/kg and H in mol/kg/bar.

`vsm_anrtl.train("VSM_aNRTL", pure)` fits Q, H and the signed τ_vi to the two unary isotherms separately at the supplied temperature. The fixed nonrandomness parameter is 0.3. The benchmark fits each temperature independently. The publication fits several temperatures together with Eq. 7.

The column heading of Table 5 and Eq. 11 identify the reported interaction energy divided by RT with τ_iv. To reproduce the Norit propane/ethane curves, the tabulated value must go to τ_vi instead. `UnaryVSM.from_table(..., sign_convention="eq_11")` applies the printed labels. `sign_convention="figure_6"` applies the convention that agrees with Fig. 6. Direct regression estimates the signed τ_vi and needs no sign conversion.

## Checks against the source

### Co-adsorption mean-field theory

For the reported 298 K Mg-MOF-74 example, the Table 1 fits give CO₂/CH₄ selectivities of 359.1 and 438.5 at 1 atm and 10 mol% CO₂, with anisotropy factors of 1 and 0.5. The corresponding Fig. 3 curves give approximately 360 and 440. [Original Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC8146500.1/c9sc03008e-f3.jpg)

### Vacancy solution model with adsorption NRTL activities

The table compares predictions with readings from the published vector curves at 0.5 bar. Each row gives the adsorbed propane mole fractions at gas-phase propane fractions of 0.2, 0.4, 0.6 and 0.8. The 12 differences with the figure convention are below 0.0014 mole fraction. [Original Fig. 6 and Table 5](https://doi.org/10.1016/j.seppur.2024.127000)

| T (K) | Fig. 6c curve | Calculated using figure convention |
|---|---|---|
| 303 | 0.6042, 0.7642, 0.8579, 0.9312 | 0.6050, 0.7645, 0.8579, 0.9311 |
| 333 | 0.5979, 0.7696, 0.8659, 0.9376 | 0.5993, 0.7697, 0.8661, 0.9376 |
| 363 | 0.5872, 0.7683, 0.8692, 0.9411 | 0.5880, 0.7686, 0.8690, 0.9407 |

For comparison, the printed sign gives 0.5330, 0.6983, 0.8046 and 0.8967 at 303 K.

## Limits

- The AFG and GIS benchmark has no independently verified site capacity for the CAMT lattice.
- The CAMT solver accepts attractive lateral terms in the single-phase regime. It rejects fits that would need a choice of the stable branch among competing free-energy minima. The geometric mean needs nonnegative lateral parameters, and `CAMT_AM` accepts no anisotropy factor other than 1.
- `CAMT_GM` and `CAMT_AM` are one model and have one enter the consensus.
- The VSM–aNRTL extrapolation flags compare each partial fugacity with the input domain of that gas.
- An equilibrium root does not establish global phase stability.
