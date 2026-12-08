# Binary adsorption models

114 workflows for 64 models in eight families. The source column identifies the paper for the mixture equation or named variant. IDs sharing an equation can use different pure-component fits, site assignments or parameter constraints.

A family is the framework that builds the mixture equilibrium: an explicit equation for competition on sites, successive layers, pure reference states at the spreading pressure of the mixture, pure gas pressures at equal loading, a lattice or a solution with vacancies, an explicit equation with a correction for unequal capacities, an equation of state for a mobile two-dimensional adsorbed phase, or a Langmuir equilibrium with activity coefficients for the adsorbates and the vacant sites. A variant stays in the family of its parent equation. Three physical effects occur in more than one family. The library gives them as attributes; see [Attributes across families](#attributes-across-families).

![Eight approaches to mixture adsorption, in the order of the earliest model of the library: competition for sites (1931), successive layers (1946), adsorbed solutions (1965), pure-component pressures at equal loading (1965), lattice occupancy (1973), unequal molecular areas (1981), a mobile two-dimensional fluid (1986) and local composition (2022).](assets/model-families.svg)

## Langmuir-type forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Extended Langmuir | [Markham & Benton (1931)](https://doi.org/10.1021/ja01353a013) | `EL_free`, `EL_common` |
| Loading-ratio correlation (LRC) | [Yon & Turnock (1971)](https://books.google.com/books?id=B0VHAQAAIAAJ&pg=PA75) | `LRC_free`, `LRC_consistent` |
| Heterogeneous extended Langmuir, correlated Gaussian energies | [Jaroniec & Rudziński (1975)](https://doi.org/10.1016/0039-6028(75)90093-X) | `JR_Gaussian_rho` |
| Competitive Toth | [Jaroniec & Tóth (1976)](https://doi.org/10.1007/BF01753693) | `Toth_common_exponent_free_q`, `Toth_consistent` |
| Extended Jovanović | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002) | `Jovanovic_mixture` |
| Heterogeneous extended Langmuir, matched energies | [Marczewski, Deryło-Marczewska & Jaroniec (1989)](https://doi.org/10.1007/BF00809278) | `HEL_matched_U` |
| Heterogeneous extended Langmuir (AHEL, uniform energies) | [Kapoor, Ritter & Yang (1990)](https://doi.org/10.1021/la00093a022) | `AHEL_uniform` |
| Extended dual-site Langmuir (EDSL) | [Mathias et al. (1996)](https://doi.org/10.1021/ie950291y) | `DSL_free_aligned`, `DSL_free_crossed`, `DSL_common_aligned`, `DSL_common_crossed`, `DSL_common_EES`, `DSL_sequential_EES`, `DSL_sequential_PP`, `DSL_sequential_PN` |
| Independent co-adsorption with volume exclusion (Dubinin) | [Stoeckli, Wintgens, Lavanchy & Stöckli (1997)](https://doi.org/10.1177/026361749701500904) | `ICA_DA` |
| Multiregion extended Langmuir (MREL) | [Bai & Yang (2001)](https://doi.org/10.1006/jcis.2001.7563) | `MREL` |
| Extended Sips–Henry | [Dilipkumar, Shukla, Zhao & Farooq (2025)](https://doi.org/10.1016/j.ces.2025.121663) | `SipsHenry_dry` |

## Multilayer forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Extended single-site BET | [Hill (1946)](https://doi.org/10.1063/1.1724130) | `BET_free`, `BET_common` |
| Double-associate model | [Jaroniec (1978)](https://doi.org/10.1007/BF01638300) | `Jaroniec_associates` |
| Extended Hüttig | [Jabłoński & Paderewski (1981)](https://doi.org/10.1007/BF00901833) | `Huttig_mixture`, `Huttig_layerwise` |
| Bilayer BET with an unlike stacking constant | [Garbacz, Dąbrowski & Jaroniec (1982)](https://doi.org/10.1016/0040-6090(82)90033-5) | `Garbacz_bilayer` |
| Extended multilayer Jovanović | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002) | `Jovanovic_multilayer` |
| Generalized BET (gBET) | [Hamid & Chen (2024)](https://doi.org/10.1021/acs.iecr.4c00666) | `gBET_VLE` |
| Extended dual-site BET (DSBET) | [Wilkins et al. (2025)](https://doi.org/10.1021/acs.iecr.5c02627) | `DBET_free_aligned`, `DBET_free_crossed`, `DBET_common_aligned`, `DBET_common_crossed`, `DBET_common_EES`, `Wilkins_selected` |

## Adsorbed solution theories

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Ideal adsorbed solution theory (IAST) | [Myers & Prausnitz (1965)](https://doi.org/10.1002/aic.690110125) | `IAST_L`, `IAST_DSL`, `IAST_S`, `IAST_T`, `IAST_T_generalized`, `IAST_tL`, `IAST_JS`, `IAST_U`, `IAST_OM`, `IAST_F`, `IAST_VSM`, `IAST_explicit_FR`, `IAST_explicit_TM`, `Franses_MLIAS`, `IAST_explicit_IFS`, `IAST_kmer_1D`, `IAST_DR`, `IAST_DA` |
| RAST (Talu SPD) | [Talu & Zwiebel (1986)](https://doi.org/10.1002/aic.690320805) | `RAST_DSL_SPD` |
| Heterogeneous ideal adsorbed solution (HIAS) | [Valenzuela, Myers, Talu & Zwiebel (1988)](https://doi.org/10.1002/aic.690340306) | `HIAS_binomial` |
| Heterogeneous ideal adsorbed solution theory | [Moon & Tien (1988)](https://doi.org/10.1016/0009-2509(88)80050-2) | `HIAS_U_matched`, `HIAS_U_SM` |
| Real adsorbed solution theory (RAST), damped Wilson | [Talu & Myers (1988)](https://doi.org/10.1002/aic.690341114) | `RAST_DSL`, `RAST_T`, `RAST_T_generalized` |
| Modified IAST (Gibbs integral from the working pressure) | [Gamba, Rota, Storti, Carrà & Morbidelli (1989)](https://doi.org/10.1002/aic.690350609) | `IAST_modified_Gamba` |
| Real adsorbed solution theory (RAST) | [Gamba, Rota, Storti, Carrà & Morbidelli (1989)](https://doi.org/10.1002/aic.690350609) | `RAST_Hildebrand` |
| Potential-theory adsorbed solution (Rudziński) | [Rudziński, Nieszporek, Moon & Rhee (1995)](https://doi.org/10.1016/0009-2509(95)00100-J) | `PT_DA` |
| Multispace adsorption model (MSAM) | [Jensen, Seaton, Gusev & O’Brien (1997)](https://doi.org/10.1021/la951510n) | `MSAM_Jensen` |
| RAST (symmetric Margules with damping, ABC) | [Siperstein & Myers (2001)](https://doi.org/10.1002/aic.690470520) | `RAST_DSL_ABC` |
| RAST (asymmetric Margules without damping) | [Tondeur, Bonnot & Luo (2004)](https://doi.org/10.1023/B:ADSO.0000039871.54178.1b) | `RAST_DSL_Margules3_const` |
| Virial excess mixing coefficient model (VEMC) | [Qi & LeVan (2005)](https://doi.org/10.1021/ie049110v) | `VEMC_T` |
| RAST (UNIQUAC) | [Sochard et al. (2010)](https://doi.org/10.1002/aic.12220) | `RAST_T_Sochard_UNIQUAC` |
| RAST (ordinary NRTL) | [Sochard et al. (2010)](https://doi.org/10.1002/aic.12220) | `RAST_T_Sochard_NRTL` |
| Segregated IAST (SIAST) | [Swisher, Lin, Kim & Smit (2013)](https://doi.org/10.1002/aic.14058) | `SIAST_DSL_aligned`, `SIAST_DSL_crossed` |
| Adsorbed solution theory (AST-aNRTL) | [Tun & Chen (2020)](https://doi.org/10.1002/aic.16243) | `aNRTL_tL_predictive` |
| RAST (asymmetric Margules with damping) | [Krishna & van Baten (2020)](https://doi.org/10.1021/acsomega.0c04491) | `RAST_DSL_Margules3`, `RAST_DSL_Margules3_capacity` |
| RAST (damped van Laar) | [Luberti et al. (2021)](https://doi.org/10.1007/s10450-021-00324-w) | `RAST_DSL_vanLaar` |
| RAST (modified NRTL) | [Yancey et al. (2022)](https://doi.org/10.1021/acs.langmuir.2c01491) | `RAST_DSL_mNRTL` |
| RAST (spreading-pressure-dependent aNRTL) | [Vyawahare et al. (2023)](https://doi.org/10.1007/s10450-023-00414-x) | `RAST_DSL_SPD_aNRTL` |
| RAST (symmetric Margules without damping) | [Kaur & Marshall (2023)](https://doi.org/10.26434/chemrxiv-2023-2cp2c) | `RAST_DSL_Margules1_const` |

## Equal-loading correlations

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Cook–Basmadjian correlation | [Cook & Basmadjian (1965)](https://doi.org/10.1002/cjce.5450430208) | `Cook_Basmadjian` |
| Kidnay–Myers simplified method | [Kidnay & Myers (1966)](https://doi.org/10.1002/aic.690120525) | `KidnayMyers` |
| Masukawa–Kobayashi equal-coverage correlation | [Masukawa & Kobayashi (1968)](https://doi.org/10.1002/aic.690140512) | `Masukawa` |

## Lattice and exchange models

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Lee lattice correlation | [Lee (1973)](https://doi.org/10.1002/cjce.5450510611) | `Lee_lattice` |
| Zeolite cage free-volume model | [Ruthven, Loughlin & Holborow (1973)](https://doi.org/10.1016/0009-2509(77)80004-3) | `Ruthven_cage` |
| Osmotic theory of adsorption | [Yakubov, Bering & Serpinskii (1977)](https://doi.org/10.1007/BF01152680) | `Osmotic_BSY` |
| Vacancy solution theory (VST), Wilson | [Suwanayuen & Danner (1980)](https://doi.org/10.1002/aic.690260113) | `VST_Wilson_original`, `VST_Wilson_shared` |
| Heterogeneous multisite occupancy | [Nitta, Kuro-Oka & Katayama (1984)](https://doi.org/10.1252/jcej.17.45) | `Nitta_heterogeneous` |
| Multisite Langmuir | [Nitta et al. (1984)](https://doi.org/10.1252/jcej.17.39) | `multisite_Langmuir` |
| Generalized statistical model | [Ruthven & Wong (1985)](https://doi.org/10.1021/i100017a005) | `Ruthven_generalized` |
| VST, Flory–Huggins | [Cochran et al. (1985)](https://doi.org/10.1002/aic.690310214) | `VST_FH_original`, `VST_FH_shared` |
| Multisite Langmuir with Bragg–Williams interactions | [Martinez & Basmadjian (1996)](https://doi.org/10.1016/S0009-2509(96)80004-2) | `MSL_W_binary` |
| Heterogeneous zeolite cavity model | [Ustinov, Vashchenko & Polyakov (2001)](https://doi.org/10.1023/A:1009561830576) | `Ustinov_cavity` |
| Multiregion multisite Langmuir (MR-MSL) | [Bai, Deng & Yang (2003)](https://doi.org/10.1021/la020838v) | `MR_MSL` |
| Co-adsorption mean-field theory (CAMT) | [Kundu, Sillar & Sauer (2020)](https://doi.org/10.1039/C9SC03008E) | `CAMT_GM`, `CAMT_AM` |
| Vacancy solution with adsorption NRTL (VSM–aNRTL) | [Santos, Reinehr, Borba & da Silva (2024)](https://doi.org/10.1016/j.seppur.2024.127000) | `VSM_aNRTL` |

## Size-corrected explicit forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| LeVan–Vermeulen approximation | [LeVan & Vermeulen (1981)](https://doi.org/10.1021/j150622a009) | `LV2` |
| Size-corrected extended Langmuir | [Van Assche et al. (2018)](https://doi.org/10.1007/s10450-018-9962-1) | `dsEL_P1`, `dsEL_P2`, `dsEL_arithmetic` |
| Size-corrected extended Langmuir (geometric mean) | [Van Assche et al. (2021)](https://doi.org/10.1021/acs.iecr.1c01657) | `dsEL_geometric` |
| Segregated explicit isotherm (SEI) | [Sharma et al. (2023)](https://doi.org/10.1080/00268976.2023.2183721) | `SEI_DSL_aligned`, `SEI_DSL_crossed` |

## Surface equations of state

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Mobile adsorption on Gaussian energy patches (Hill–de Boer) | [Nakahara (1986)](https://doi.org/10.1016/0009-2509(86)87126-3) | `Nakahara_HdB` |
| Mobile patchwise model | [Nitta, Yamaguchi, Tokunaga & Katayama (1991)](https://doi.org/10.1252/jcej.24.312) | `Nitta_mobile` |
| Two-dimensional equation of state | [Zhou, Hall, Gasem & Robinson (1994)](https://doi.org/10.1021/ie00029a026) | `EOS2D_vdW`, `EOS2D_ZGR`, `EOS2D_Eyring`, `EOS2D_SRK`, `EOS2D_PR` |
| Scaled-particle hard-disc mixture | [Franses, Siddiqui, Ahn, Chang & Wang (1995)](https://doi.org/10.1021/la00008a050) | `Franses_SPT` |

## Thermodynamic Langmuir models

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Generalized Langmuir (gL) | [Hamid, Vyawahare, Tun & Chen (2022)](https://doi.org/10.1002/aic.17663) | `Chen_gL_predictive`, `Chen_gL` |

## Attributes across families

![Three physical effects that occur in several families: nonideal mixing in the adsorbed phase, energetic heterogeneity and a size effect. The middle panel counts the models with each effect in each family, and the right panel counts the models in each combination of the three.](assets/model-attributes.svg)

**`nonideality`.** The model of nonideal mixing in the adsorbed phase. Wilson, the NRTL forms and UNIQUAC are local-composition models.

| Value | Families | Workflow IDs |
| --- | --- | --- |
| Wilson | Lattice and exchange models, Adsorbed solution theories | `VST_Wilson_original`, `VST_Wilson_shared`, `RAST_DSL`, `RAST_T`, `RAST_T_generalized` |
| Flory-Huggins | Lattice and exchange models | `VST_FH_original`, `VST_FH_shared` |
| aNRTL | Adsorbed solution theories, Thermodynamic Langmuir models, Lattice and exchange models, Multilayer forms | `aNRTL_tL_predictive`, `Chen_gL_predictive`, `Chen_gL`, `VSM_aNRTL`, `gBET_VLE`, `RAST_DSL_SPD_aNRTL` |
| mNRTL | Adsorbed solution theories | `RAST_DSL_mNRTL` |
| SPD | Adsorbed solution theories | `RAST_DSL_SPD` |
| mean-field | Lattice and exchange models, Surface equations of state | `CAMT_GM`, `CAMT_AM`, `EOS2D_vdW`, `EOS2D_ZGR`, `EOS2D_Eyring`, `EOS2D_SRK`, `EOS2D_PR`, `Nitta_mobile`, `MSL_W_binary`, `Nakahara_HdB` |
| ABC | Adsorbed solution theories | `RAST_DSL_ABC` |
| van Laar | Adsorbed solution theories | `RAST_DSL_vanLaar` |
| NRTL | Adsorbed solution theories | `RAST_T_Sochard_NRTL` |
| UNIQUAC | Adsorbed solution theories | `RAST_T_Sochard_UNIQUAC` |
| virial | Adsorbed solution theories | `VEMC_T` |
| Margules | Adsorbed solution theories | `RAST_DSL_Margules3`, `RAST_DSL_Margules1_const`, `RAST_DSL_Margules3_const`, `RAST_DSL_Margules3_capacity` |
| osmotic | Lattice and exchange models | `Osmotic_BSY` |
| regular solution | Lattice and exchange models, Adsorbed solution theories | `Lee_lattice`, `RAST_Hildebrand` |

**`heterogeneity`.** An explicit description of energetic heterogeneity (sites of different adsorption energy) in the mixture calculation. A pure-component isotherm with an exponent (Sips, Toth) or with two terms as the input of a solution theory does not count.

| Value | Families | Workflow IDs |
| --- | --- | --- |
| two-site | Langmuir-type forms, Size-corrected explicit forms, Multilayer forms, Adsorbed solution theories | `DSL_free_aligned`, `DSL_free_crossed`, `DSL_common_aligned`, `DSL_common_crossed`, `DSL_common_EES`, `SEI_DSL_aligned`, `SEI_DSL_crossed`, `DBET_free_aligned`, `DBET_free_crossed`, `DBET_common_aligned`, `DBET_common_crossed`, `DBET_common_EES`, `SIAST_DSL_aligned`, `SIAST_DSL_crossed`, `Wilkins_selected`, `DSL_sequential_EES`, `DSL_sequential_PP`, `DSL_sequential_PN` |
| regions | Langmuir-type forms, Lattice and exchange models, Adsorbed solution theories | `MREL`, `MR_MSL`, `MSAM_Jensen` |
| energy distribution | Langmuir-type forms, Adsorbed solution theories, Surface equations of state | `AHEL_uniform`, `HIAS_binomial`, `Nitta_mobile`, `HEL_matched_U`, `HIAS_U_matched`, `HIAS_U_SM`, `JR_Gaussian_rho`, `Nakahara_HdB` |
| site types | Lattice and exchange models | `Nitta_heterogeneous`, `Ustinov_cavity` |

**`size_effect`.** An explicit term or input for unequal molecular sizes or saturation capacities. The Flory–Huggins and UNIQUAC activity coefficient models also have size terms; these are in `nonideality`.

| Value | Families | Workflow IDs |
| --- | --- | --- |
| capacity correction | Size-corrected explicit forms | `LV2`, `dsEL_P1`, `dsEL_P2`, `dsEL_arithmetic`, `dsEL_geometric`, `SEI_DSL_aligned`, `SEI_DSL_crossed` |
| multisite | Lattice and exchange models, Adsorbed solution theories | `multisite_Langmuir`, `MR_MSL`, `Nitta_heterogeneous`, `MSL_W_binary`, `IAST_kmer_1D` |
| area ratio | Thermodynamic Langmuir models, Multilayer forms, Equal-loading correlations | `Chen_gL_predictive`, `Chen_gL`, `gBET_VLE`, `Masukawa` |
| regions | Langmuir-type forms | `MREL` |
| cage free volume | Lattice and exchange models | `Ruthven_cage` |
| covolume | Surface equations of state | `EOS2D_vdW`, `EOS2D_ZGR`, `EOS2D_Eyring`, `EOS2D_SRK`, `EOS2D_PR`, `Franses_SPT`, `Nitta_mobile`, `Nakahara_HdB` |

## Reading the provenance

- **Gas-mixture equations and pure-component inputs.** Markham and Benton give the gas-mixture Langmuir form. [Langmuir (1918)](https://doi.org/10.1021/ja02242a004) describes a pure gas. IAST uses the same Myers–Prausnitz mixture model with different inputs, including [Sips (1948)](https://doi.org/10.1063/1.1746922), [Tóth (1971)](https://cir.nii.ac.jp/crid/1573387449959730304), [Jensen–Seaton (1996)](https://doi.org/10.1021/la9509460) and [thermodynamic Langmuir (2020)](https://doi.org/10.1007/s10450-019-00185-4). The fit labelled `T_generalized` widens the allowed Tóth exponent.
- **Sites and layers.** Mathias et al. give an early binary dual-site Langmuir treatment. [Ritter et al. (2011)](https://doi.org/10.1021/la104965w) compare site assignments. PP (perfect positive correlation of the site energies; IDs ending in `_aligned`) pairs the two stronger terms, and PN (perfect negative correlation; IDs ending in `_crossed`) pairs a stronger term with a weaker one. Gritti and Guiochon derived the competitive single-site BET form for liquid adsorption; [Wilkins et al. (2025)](https://doi.org/10.1021/acs.iecr.5c02627) give its gas-pressure form and dual-site extension.
- **Activity coefficient models.** The damped Wilson, modified NRTL and Talu SPD rows name the specific RAST formulations. [Yancey et al. (2022)](https://doi.org/10.1021/acs.langmuir.2c01491) used DSL inputs for these three and Jensen–Seaton inputs for IAST. SPD predicts adsorbed mole fractions on one calibrated isobar. For AST–aNRTL, [Kaur et al. (2019)](https://doi.org/10.1007/s10450-019-00127-0) give the activity coefficient model and Tun and Chen give the prediction from pure-component data that is used here.
- **Control.** `IAST_tabulated` interpolates measured or simulated pure-component loadings and uses the [IAST mixture model (1965)](https://doi.org/10.1002/aic.690110125). Select it separately. [Interpolation implementation, Simon et al. (2016)](https://doi.org/10.1016/j.cpc.2015.11.016)

## Using the workflows

The [century review](literature/century.md) gives the data required by each new workflow, worked examples and the models that require separate measurements.

RAST–Margules has five workflows. The [equations and selection table](models/rast-margules.md) distinguish symmetric and asymmetric composition dependence, and fitted, capacity-derived or absent spreading-pressure damping.

Sochard's NRTL and UNIQUAC fits use ordinary, composition-dependent activities and separate binary adsorption data. UNIQUAC requires dimensionless molecular volume and surface parameters in component order (`--uniquac-volume R1 R2 --uniquac-surface Q1 Q2`). These equations may retain nonideal activity coefficients at vanishing total loading. [Sochard et al.](https://doi.org/10.1002/aic.12220)

The extended BET workflows (`BET_free`, `BET_common` and the five `DBET_*` workflows) fit the multilayer constant ℓ of each gas by default. The BET terms of a gas diverge at the fugacity 1/ℓ. For a vapor with a known saturation fugacity, supply `--saturation-fugacity` with a CSV of `T_K`, `component` (the name in the pure-component file, or 1 or 2) and `f_sat_bar`. These workflows then hold ℓ = 1/f<sub>sat</sub> for that gas and temperature and fit only the other parameters. Well below the critical point, f<sub>sat</sub> is close to the vapor pressure. A gas or temperature without a row keeps the fitted ℓ. The saturation fugacity must exceed the largest pure-component fugacity of the gas. In `DBET_common_EES` the second gas has no multilayer term, so only the value of the first gas applies. The option cannot be combined with `--temperature-fit heat`.

```
T_K,component,f_sat_bar
298.15,water,0.0317
```

For generalized BET supply `--gbet-input` with the temperature-specific first-layer parameters and dew points at the evaluated gas compositions. For `RAST_DSL_SPD_aNRTL` supply the independent reference vacancy capacity using `--vacancy-capacity` (mol/kg). ABC and damped van Laar use binary calibration at the evaluation temperature. [Literature survey](literature/README.md)

Supply two pure-component isotherms at one temperature, component fugacities in bar and absolute loadings in mol/kg. RAST and calibrated generalized Langmuir also need separate binary data. Both generalized Langmuir variants require molecular area ratios, and CAMT needs the shared site capacity. The [workflow table](../src/mixture_isotherms/data/workflows.csv) lists inputs, calibration, fitting choices and sources by ID.

Use `mixisobench workflows --format grouped` to browse the families or `mixisobench predict --workflow all` to select all numbered workflows. [Examples](../examples/synthetic/README.md) · [Saved paper benchmarks](guides/paper-benchmark.md)

## Model notes

For dual-site BET, [workflow 67](models/wilkins.md) fits the pure-component isotherms and calculates component loadings for the selected or eligible site assignments. Automatic pure-component fit selection and binary calibration are available.

For the physical inputs to the heterogeneous Nitta and Ruthven cage models, see [heterogeneous sites and zeolite cages](models/zeolite-models.md). For the Jensen multispace and Ustinov cavity workflows, see [multispace adsorption and cavity filling](models/multispace-and-cavity.md).

Equations, inputs and the check against the source for these models: [site and occupancy fits](models/site-models.md) · [multiregion Langmuir](models/multiregion.md) · [heterogeneous surfaces](models/heterogeneous-surfaces.md) · [CAMT and VSM–aNRTL](models/camt-vsm-anrtl.md) · [generalized BET](models/gbet.md) · [composition-dependent RAST](models/sochard.md) · [virial excess mixing coefficients](models/vemc.md) · [two-dimensional equations of state](models/surface-eos.md) · [workflows from the second literature search](models/literature-workflows.md)
