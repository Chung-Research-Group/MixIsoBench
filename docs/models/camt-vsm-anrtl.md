# CAMT and VSM–aNRTL

Both models calculate component loadings from pure isotherms. Their additional inputs and definitions of coverage differ.

## Co-adsorption mean field theory

Kundu, Sillar and Sauer represent the solid by a lattice of shared sites. At fixed temperature the site capacity in mol/kg sets both fractional coverages. It can come from a measured site count for a material where a molecule occupies one site. The AFG and GIS benchmark has no independently verified site capacity for this lattice. [Kundu et al., 2020](https://doi.org/10.1039/C9SC03008E)

Supply two unary datasets to `camt.train(pure, site_capacity=...)`. Equation 24 fits an affinity and a lateral attraction for each gas. Equation 26 uses their geometric mean for unlike molecules. The optional `anisotropy` factor represents independently obtained information on adjacent molecules in the adsorbed mixture (Eqs. 28–30). The default is 1. Both gas fugacities are in bar and output loadings are in mol/kg. The solver supports attractive lateral terms in the single-phase regime. It rejects fits that would require assigning a stable branch among competing free-energy minima.

For the reported 298 K Mg-MOF-74 example, the Table 1 fits give CO₂/CH₄ selectivities of 359.1 and 438.5 at 1 atm and 10 mol% CO₂, with anisotropy factors of 1 and 0.5. The corresponding Fig. 3 curves read approximately 360 and 440. [Original Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC8146500.1/c9sc03008e-f3.jpg)

## Vacancy solution model with adsorption NRTL activities

Santos et al. treat vacancies as a third species and calculate their activity coefficient along with those of both adsorbates. At one temperature each unary isotherm gives a capacity Q, Henry coefficient H and dimensionless vacancy–gas interaction τ_vi. The adsorbate–adsorbate interaction follows from the difference of the two gas–vacancy interactions in Eq. 29. Fugacities are in bar, Q in mol/kg, and H in mol/kg/bar. The coefficient designated b in Eq. 12 has the units of a Henry slope because the prefactor is Q/b. [Santos et al., 2024](https://doi.org/10.1016/j.seppur.2024.127000)

`vsm_anrtl.train("VSM_aNRTL", pure)` fits Q, H and signed τ_vi to both unary isotherms separately at the supplied temperature. The fixed nonrandomness parameter is 0.3. The benchmark fits each temperature independently. The publication fits several temperatures simultaneously with Eq. 7. For a specific pair of parameter triples, `Prediction("VSM_aNRTL", parameters, fit_ranges_bar)` evaluates Eqs. 17 and 24–29. The mixture saturation capacity is the vacancy-free mole-fraction average of the two pure capacities (Reinehr Eq. 2.79). Extrapolation flags compare each partial fugacity with that gas's input domain. An equilibrium root does not establish global phase stability. [Journal equations](https://doi.org/10.1016/j.seppur.2024.127000) and [Reinehr thesis](https://tede.unioeste.br/handle/tede/8496)

### Published parameter sign

The Table 5 column heading and Eq. 11 identify the reported interaction energy divided by RT with τ_iv. To reproduce the Norit propane/ethane curves, the tabulated value must instead be assigned to τ_vi. `UnaryVSM.from_table(..., sign_convention="eq_11")` applies the printed labels. `sign_convention="figure_6"` applies the convention verified against Fig. 6. Direct regression estimates signed τ_vi and needs no sign conversion.

The table below compares predictions with readings from the published vector curves at 0.5 bar. Each row lists adsorbed propane mole fractions at gas-phase propane fractions of 0.2, 0.4, 0.6 and 0.8. The 12 discrepancies with the figure convention are below 0.0014 mole fraction. [Original Fig. 6 and Table 5](https://doi.org/10.1016/j.seppur.2024.127000)

| T (K) | Fig. 6c curve | Calculated using figure convention |
|---|---|---|
| 303 | 0.6042, 0.7642, 0.8579, 0.9312 | 0.6050, 0.7645, 0.8579, 0.9311 |
| 333 | 0.5979, 0.7696, 0.8659, 0.9376 | 0.5993, 0.7697, 0.8661, 0.9376 |
| 363 | 0.5872, 0.7683, 0.8692, 0.9411 | 0.5880, 0.7686, 0.8690, 0.9407 |

For comparison, the printed sign yields 0.5330, 0.6983, 0.8046 and 0.8967 at 303 K. The implementation uses the journal's temperature dependence in Eq. 7 and the exponential of the surface work in Eq. 28. These differ from the coauthor's thesis in Eqs. 2.42 and 4.25.
