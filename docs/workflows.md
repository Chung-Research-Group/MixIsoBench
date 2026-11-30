# Binary adsorption workflows

The numbered workflows below follow the order printed by `mixisobench workflows`. The 44 entries cover 17 model forms. A workflow specifies the mixture equation, the pure isotherms fitted to it, and any constraints, term pairing or binary calibration. The tables give the exact, case-sensitive IDs accepted by `mixisobench predict --workflow`.

All entries use **two pure isotherms at the requested temperature**, with fugacity in bar and absolute uptake in mol/kg of adsorbent. Four workflows also fit independent binary data (39–41 and 44). For these, supply both component loadings via `--calibration` and reserve separate states for checking predictions. The two generalized Langmuir workflows (43–44) also require molecular area ratios. The other 39 workflows need only the two pure isotherms.

In the tables, **free** capacities can differ between gases. A **shared** site capacity is the same for both gases on that site and may differ between sites. For two-term fits, **aligned** pairs the stronger term of each gas with the stronger term of the other gas. **Crossed** pairs the stronger term of one with the weaker term of the other. Strength means Langmuir affinity for dual-site Langmuir (DSL) and first-layer minus higher-layer affinity for dual-site BET. Both pairings are hypotheses about which molecules compete on a site.

## Langmuir-type forms

Extended Langmuir, the loading-ratio correlation (LRC) and competitive Toth each use a single competitive expression. The extended dual-site Langmuir model (EDSL) instead adds the contributions of two pairs of terms. Sharing parameters across gases constrains the pure fits, so the common-capacity variants can give different pure and mixture curves. [Langmuir isotherm](https://doi.org/10.1021/ja01353a013), [LRC, Toth and consistency conditions](https://doi.org/10.1021/la981341h), [Dual-site Langmuir mixtures](https://doi.org/10.1021/ie950291y), [Term pairing and mixture predictions](https://doi.org/10.1007/s10450-018-00004-2)

| No. | CLI ID | Pure fit and mixing rule |
| ---: | --- | --- |
| 1 | `EL_free` | Extended Langmuir with a separately fitted saturation capacity for each gas. |
| 2 | `EL_common` | Extended Langmuir with one saturation capacity shared by both gases. |
| 3 | `LRC_free` | LRC with independent Sips capacities and exponents for the two gases. |
| 4 | `LRC_consistent` | LRC with a common ratio of saturation capacity to Sips exponent. |
| 5 | `Toth_common_exponent_free_q` | Competitive Toth with a shared exponent and separate capacities. |
| 6 | `Toth_consistent` | Competitive Toth with both the exponent and capacity shared. |
| 7 | `DSL_free_aligned` | Independent DSL fits, aligned term pairing. |
| 8 | `DSL_free_crossed` | The same independent DSL fits, crossed term pairing. |
| 9 | `DSL_common_aligned` | Shared capacity for each aligned pair of terms. |
| 10 | `DSL_common_crossed` | Shared capacity for each crossed pair of terms. |
| 11 | `DSL_common_EES` | Shared capacities. Component 1 has two affinities, while component 2 has the same affinity on both sites. |

## Size-corrected explicit forms

The first five entries here start from two independent single-site Langmuir fits. The size-corrected extended Langmuir model accounts for unequal fitted capacities using two possible filling orders. The segregated explicit isotherm (SEI) applies the size correction separately to each pair of DSL terms. [LeVan–Vermeulen approximation](https://doi.org/10.1021/j150622a009), [Filling-order model](https://doi.org/10.1007/s10450-018-9962-1), [Geometric averaging and size effects](https://doi.org/10.1021/acs.iecr.1c01657), [Comparison of explicit forms](https://doi.org/10.1007/s10450-024-00437-y), [Segregated explicit isotherm](https://doi.org/10.1080/00268976.2023.2183721)

| No. | CLI ID | Mixture prediction |
| ---: | --- | --- |
| 12 | `LV2` | Two-term LeVan–Vermeulen approximation to ideal adsorbed solution theory, including its logarithmic correction. |
| 13 | `dsEL_P1` | Evaluate the filling order from smaller to larger fitted saturation capacity. |
| 14 | `dsEL_P2` | Evaluate the reverse filling order. |
| 15 | `dsEL_arithmetic` | Average the two predicted uptakes for each gas, $(q_{i,\mathrm{P1}} + q_{i,\mathrm{P2}})/2$. |
| 16 | `dsEL_geometric` | Take the geometric mean of the two predicted uptakes for each gas, $\sqrt{q_{i,\mathrm{P1}}\,q_{i,\mathrm{P2}}}$. |
| 17 | `SEI_DSL_aligned` | Apply the smaller-to-larger capacity rule within each aligned site pair, then sum the two site contributions. |
| 18 | `SEI_DSL_crossed` | Apply that rule within each crossed site pair, then sum. |

## Lattice and exchange models

Vacancy solution theory (VST) treats the vacant part of the surface as a solution component. Its original closure averages the two pure-component capacities using the adsorbed mole fractions of the gases. The shared-capacity fit uses a single capacity. Multisite Langmuir instead assigns each molecule a number of sites that it occupies on a common lattice. [Wilson VST](https://doi.org/10.1002/aic.690260113), [Flory–Huggins VST](https://doi.org/10.1002/aic.690310214), [VST capacity constraints](https://doi.org/10.1007/s10450-026-00678-z), [Multisite occupancy model](https://doi.org/10.1252/jcej.17.39)

| No. | CLI ID | Pure fit and mixing rule |
| ---: | --- | --- |
| 19 | `VST_Wilson_original` | Wilson activities with separate pure-component capacities. |
| 20 | `VST_Wilson_shared` | Wilson activities with one jointly fitted capacity. |
| 21 | `VST_FH_original` | Flory–Huggins activities with separate pure-component capacities. |
| 22 | `VST_FH_shared` | Flory–Huggins activities with one jointly fitted capacity. |
| 23 | `multisite_Langmuir` | Fit a common lattice site capacity and a separate affinity and site occupancy for each gas. The fitted occupancies can be noninteger. |

## Multilayer forms

The extended Brunauer–Emmett–Teller (BET) equation distinguishes adsorption in the first layer from adsorption in higher layers. The dual-site model (DSBET) sums two site contributions. Predictions are available only within the finite domain of the mixture equation. [Competitive BET form](https://doi.org/10.1016/S0021-9797(03)00332-1), [Dual-site BET for gas mixtures](https://doi.org/10.1021/acs.iecr.5c02627)

| No. | CLI ID | Pure fit and mixing rule |
| ---: | --- | --- |
| 24 | `BET_free` | Single-site BET with a separate first-layer capacity for each gas. |
| 25 | `BET_common` | Single-site BET with a shared first-layer capacity. |
| 26 | `DBET_free_aligned` | Independent dual-site BET fits, aligned term pairing. |
| 27 | `DBET_free_crossed` | The same independent dual-site BET fits, crossed term pairing. |
| 28 | `DBET_common_aligned` | Dual-site BET with shared capacity on each aligned site pair. |
| 29 | `DBET_common_crossed` | Dual-site BET with shared capacity on each crossed site pair. |
| 30 | `DBET_common_EES` | Component 1 has two BET terms. Component 2 has equal first-layer affinity on the two sites and zero higher-layer affinity. Paired site capacities are shared. |

## Adsorbed solution theories

Ideal adsorbed solution theory (IAST) relates each gas in the mixture to its pure isotherm at the same temperature and spreading pressure. Rows 31–36 change only the choice of pure isotherm. Segregated IAST applies the ideal solution calculation separately on each site. The three real adsorbed solution theory (RAST) workflows fit two Wilson interaction parameters and a spreading-pressure damping coefficient to both binary component loadings. The adsorbed nonrandom two-liquid (aNRTL) workflow obtains its cross-interaction parameter from the pure fits. [IAST](https://doi.org/10.1002/aic.690110125), [Segregated IAST](https://doi.org/10.1002/aic.14058), [Spreading-pressure-dependent RAST](https://doi.org/10.1002/aic.690341114), [Thermodynamic Langmuir and predictive aNRTL](https://doi.org/10.1002/aic.16243)

| No. | CLI ID | Pure input and mixture treatment |
| ---: | --- | --- |
| 31 | `IAST_L` | IAST with single-site Langmuir fits. |
| 32 | `IAST_DSL` | IAST with each whole dual-site Langmuir isotherm. |
| 33 | `IAST_S` | IAST with Sips fits. |
| 34 | `IAST_T` | IAST with Toth fits, exponent t ≤ 1. |
| 35 | `IAST_T_generalized` | IAST with the same Toth equation and a wider range of fitted exponents, t ≤ 5. |
| 36 | `IAST_tL` | IAST with thermodynamic Langmuir (tL) pure isotherms. |
| 37 | `SIAST_DSL_aligned` | IAST on each aligned DSL term pair, then sum. |
| 38 | `SIAST_DSL_crossed` | IAST on each crossed DSL term pair, then sum. |
| 39 | `RAST_DSL` | Damped Wilson RAST with DSL pure fits. **Binary calibration required.** |
| 40 | `RAST_T` | Damped Wilson RAST with Toth pure fits, t ≤ 1. **Binary calibration required.** |
| 41 | `RAST_T_generalized` | Damped Wilson RAST with Toth pure fits, t ≤ 5. **Binary calibration required.** |
| 42 | `aNRTL_tL_predictive` | Use tL pure fits and derive the gas–gas aNRTL interaction parameter from the difference between the two fitted gas–vacancy parameters. |

## Local-composition models

Chen's generalized Langmuir (gL) model uses local-composition activity coefficients and explicit molecular footprints. Both variants require `--area-ratios R1 R2`, the positive, dimensionless molecular area of each adsorbate divided by the vacancy area, in component order. Component 1 sets the common surface area in the implementation. [Generalized Langmuir theory](https://doi.org/10.1002/aic.17663), [Thermodynamic formulation for process simulation](https://doi.org/10.1021/acs.langmuir.4c02579)

| No. | CLI ID | Pure input and mixture treatment |
| ---: | --- | --- |
| 43 | `Chen_gL_predictive` | Fit the pure isotherms and set the gas–gas interaction parameter to zero. **Area ratios required.** |
| 44 | `Chen_gL` | Keep the pure fit and estimate the gas–gas interaction parameter from binary component loadings. **Area ratios and binary calibration required.** |

## Additional control

`IAST_tabulated` holds the IAST mixing rule fixed and uses piecewise linear interpolation of each pure loading against fugacity. Below the first positive observation the curve joins the origin linearly. If IAST requires a pure fugacity above the measured maximum for either gas, the code returns no prediction. Comparing this control with a fitted IAST workflow tests how much the choice of pure fit changes mixture predictions. Select the control explicitly to run it alongside numbered workflows. The `all` selector runs rows 1–44. [IAST with interpolated pure isotherms](https://doi.org/10.1016/j.cpc.2015.11.016)
## Additional literature workflows

Yancey et al. evaluated three pure isotherms under IAST and three activity models under RAST with DSL pure inputs. The original catalog includes IAST with DSL or Toth and DSL with spreading-pressure-modified Wilson. The following additional IDs complete the six model combinations in that study. The original mixture combined HFC-125 and HFC-32 on zeolite 5A at 298.15 K and 1 bar. [Original article, equations 1–3 and 31–37](https://doi.org/10.1021/acs.langmuir.2c01491)

| CLI ID | Required input at each temperature | Prediction |
| --- | --- | --- |
| `IAST_JS` | Two pure isotherms. Fit Henry coefficient, capacity, compressibility and shape exponent for each component. | Absolute component loadings using IAST and the integrated Jensen–Seaton isotherms. |
| `RAST_DSL_mNRTL` | Two pure DSL fits and separate binary calibration data. | Absolute component loadings using spreading-pressure-damped NRTL and the excess contribution to inverse total loading. |
| `RAST_DSL_SPD` | Two pure DSL fits and a binary composition series on a single isobar. | Adsorbed mole fractions (`x1_pred`, `x2_pred`) on the calibrated isobar. The uptake and error columns are empty. |

For a fresh-data fit, modified NRTL estimates two directional interactions and the damping coefficient from both component loadings. The CLI fixes the nonrandomness parameter at 0.20. SPD estimates four parameters from the measured adsorbed composition at four or more distinct interior gas compositions at the evaluation pressure. The fit also checks local identifiability. Supply separate calibration and evaluation CSV files.

Using the printed Jensen–Seaton pure parameters, the largest selectivity difference from Table S6 over its ten mixed compositions is 0.18 (selectivity is dimensionless). The article fitted all three activity models to activity coefficients inferred from experiment. Its Table 4 contains calculated component uptakes for modified NRTL. With the printed parameters, our implementation follows the published equations and reproduces the three mixed-point adsorbed mole fractions within 0.001. Across those points the largest component-loading difference from Table 4 is 0.060 mol/kg. For SPD at a gas mole fraction of 0.75 HFC-125, the printed equations and parameters give a selectivity of 10.76 compared with the tabulated 10.46. The reasons for the residual differences are unresolved. The terms Talu SPD and modified Wilson refer to different activity models.
