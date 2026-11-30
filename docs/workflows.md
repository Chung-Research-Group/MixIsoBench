# Binary adsorption models

60 workflows in 6 families. The source column identifies the paper for the mixture equation or named variant. IDs sharing an equation can use different pure fits, site assignments or parameter constraints.

![Six views of an adsorbed mixture: competition for sites, unequal molecular footprints, occupation of a lattice, growth of successive layers, mixing in an adsorbed solution, and the neighbours around an adsorbed molecule.](assets/model-families.svg)

## Langmuir-type forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Extended Langmuir | [Markham & Benton (1931)](https://doi.org/10.1021/ja01353a013) | `EL_free`, `EL_common` |
| Loading-ratio correlation (LRC) | [Yon & Turnock (1971)](https://books.google.com/books?id=B0VHAQAAIAAJ&pg=PA75) | `LRC_free`, `LRC_consistent` |
| Competitive Toth | [Jaroniec & Tóth (1976)](https://doi.org/10.1007/BF01753693) | `Toth_common_exponent_free_q`, `Toth_consistent` |
| Heterogeneous extended Langmuir (AHEL, uniform energies) | [Kapoor, Ritter & Yang (1990)](https://doi.org/10.1021/la00093a022) | `AHEL_uniform` |
| Extended dual-site Langmuir (EDSL) | [Mathias et al. (1996)](https://doi.org/10.1021/ie950291y) | `DSL_free_aligned`, `DSL_free_crossed`, `DSL_common_aligned`, `DSL_common_crossed`, `DSL_common_EES` |
| Multiregion extended Langmuir (MREL) | [Bai & Yang (2001)](https://doi.org/10.1006/jcis.2001.7563) | `MREL` |

## Size-corrected explicit forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| LeVan–Vermeulen approximation | [LeVan & Vermeulen (1981)](https://doi.org/10.1021/j150622a009) | `LV2` |
| Size-corrected extended Langmuir | [Van Assche et al. (2018)](https://doi.org/10.1007/s10450-018-9962-1) | `dsEL_P1`, `dsEL_P2`, `dsEL_arithmetic` |
| Size-corrected extended Langmuir (geometric mean) | [Van Assche et al. (2021)](https://doi.org/10.1021/acs.iecr.1c01657) | `dsEL_geometric` |
| Segregated explicit isotherm (SEI) | [Sharma et al. (2023)](https://doi.org/10.1080/00268976.2023.2183721) | `SEI_DSL_aligned`, `SEI_DSL_crossed` |

## Lattice and exchange models

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Vacancy solution theory (VST), Wilson | [Suwanayuen & Danner (1980)](https://doi.org/10.1002/aic.690260113) | `VST_Wilson_original`, `VST_Wilson_shared` |
| Multisite Langmuir | [Nitta et al. (1984)](https://doi.org/10.1252/jcej.17.39) | `multisite_Langmuir` |
| VST, Flory–Huggins | [Cochran et al. (1985)](https://doi.org/10.1002/aic.690310214) | `VST_FH_original`, `VST_FH_shared` |
| Multiregion multisite Langmuir (MR-MSL) | [Bai, Deng & Yang (2003)](https://doi.org/10.1021/la020838v) | `MR_MSL` |
| Co-adsorption mean-field theory (CAMT) | [Kundu, Sillar & Sauer (2020)](https://doi.org/10.1039/C9SC03008E) | `CAMT_GM` |
| Vacancy solution with adsorption NRTL (VSM–aNRTL) | [Santos, Reinehr, Borba & da Silva (2024)](https://doi.org/10.1016/j.seppur.2024.127000) | `VSM_aNRTL` |

## Multilayer forms

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Extended single-site BET | [Gritti & Guiochon (2003)](https://doi.org/10.1016/S0021-9797(03)00332-1) | `BET_free`, `BET_common` |
| Generalized BET (gBET) | [Hamid & Chen (2024)](https://doi.org/10.1021/acs.iecr.4c00666) | `gBET_VLE` |
| Extended dual-site BET (DSBET) | [Wilkins et al. (2025)](https://doi.org/10.1021/acs.iecr.5c02627) | `DBET_free_aligned`, `DBET_free_crossed`, `DBET_common_aligned`, `DBET_common_crossed`, `DBET_common_EES` |

## Adsorbed solution theories

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Ideal adsorbed solution theory (IAST) | [Myers & Prausnitz (1965)](https://doi.org/10.1002/aic.690110125) | `IAST_L`, `IAST_DSL`, `IAST_S`, `IAST_T`, `IAST_T_generalized`, `IAST_tL`, `IAST_JS` |
| RAST (Talu SPD) | [Talu & Zwiebel (1986)](https://doi.org/10.1002/aic.690320805) | `RAST_DSL_SPD` |
| Heterogeneous ideal adsorbed solution (HIAS) | [Valenzuela, Myers, Talu & Zwiebel (1988)](https://doi.org/10.1002/aic.690340306) | `HIAS_binomial` |
| Real adsorbed solution theory (RAST), damped Wilson | [Talu & Myers (1988)](https://doi.org/10.1002/aic.690341114) | `RAST_DSL`, `RAST_T`, `RAST_T_generalized` |
| RAST (Siperstein–Myers ABC) | [Siperstein & Myers (2001)](https://doi.org/10.1002/aic.690470520) | `RAST_DSL_ABC` |
| Virial excess mixing coefficient model (VEMC) | [Qi & LeVan (2005)](https://doi.org/10.1021/ie049110v) | `VEMC_T` |
| RAST (UNIQUAC) | [Sochard et al. (2010)](https://doi.org/10.1002/aic.12220) | `RAST_T_Sochard_UNIQUAC` |
| RAST (ordinary NRTL) | [Sochard et al. (2010)](https://doi.org/10.1002/aic.12220) | `RAST_T_Sochard_NRTL` |
| Segregated IAST (SIAST) | [Swisher, Lin, Kim & Smit (2013)](https://doi.org/10.1002/aic.14058) | `SIAST_DSL_aligned`, `SIAST_DSL_crossed` |
| Adsorbed solution theory (AST-aNRTL) | [Tun & Chen (2020)](https://doi.org/10.1002/aic.16243) | `aNRTL_tL_predictive` |
| RAST (damped van Laar) | [Luberti et al. (2021)](https://doi.org/10.1007/s10450-021-00324-w) | `RAST_DSL_vanLaar` |
| RAST (modified NRTL) | [Yancey et al. (2022)](https://doi.org/10.1021/acs.langmuir.2c01491) | `RAST_DSL_mNRTL` |
| RAST (spreading-pressure-dependent aNRTL) | [Vyawahare et al. (2023)](https://doi.org/10.1007/s10450-023-00414-x) | `RAST_DSL_SPD_aNRTL` |

## Local-composition models

| Model | Formulation source | Workflow IDs |
| --- | --- | --- |
| Generalized Langmuir (gL) | [Hamid, Vyawahare, Tun & Chen (2022)](https://doi.org/10.1002/aic.17663) | `Chen_gL_predictive`, `Chen_gL` |

## Reading the provenance

- **Gas-mixture equations and pure inputs.** Markham and Benton give the gas-mixture Langmuir form. [Langmuir (1918)](https://doi.org/10.1021/ja02242a004) describes a pure gas. IAST uses the same Myers–Prausnitz mixture rule with different inputs, including [Sips (1948)](https://doi.org/10.1063/1.1746922), [Tóth (1971)](https://cir.nii.ac.jp/crid/1573387449959730304), [Jensen–Seaton (1996)](https://doi.org/10.1021/la9509460) and [thermodynamic Langmuir (2020)](https://doi.org/10.1007/s10450-019-00185-4). The fit labelled `T_generalized` widens the allowed Tóth exponent.
- **Sites and layers.** Mathias et al. give an early binary dual-site Langmuir treatment. [Ritter et al. (2011)](https://doi.org/10.1021/la104965w) compare site assignments. Aligned pairs the two stronger terms, crossed pairs a stronger term with a weaker one. Gritti and Guiochon derived the competitive single-site BET form for liquid adsorption; [Wilkins et al. (2025)](https://doi.org/10.1021/acs.iecr.5c02627) give its gas-pressure form and dual-site extension.
- **Activity models.** The damped Wilson, modified NRTL and Talu SPD rows name the specific RAST formulations. [Yancey et al. (2022)](https://doi.org/10.1021/acs.langmuir.2c01491) used DSL inputs for these three and Jensen–Seaton inputs for IAST. SPD predicts adsorbed mole fractions on one calibrated isobar. For AST–aNRTL, [Kaur et al. (2019)](https://doi.org/10.1007/s10450-019-00127-0) give the activity model and Tun and Chen give the pure-data prediction used here.
- **Control.** `IAST_tabulated` interpolates measured or simulated pure loadings and uses the [IAST mixture rule (1965)](https://doi.org/10.1002/aic.690110125). Select it separately. [Interpolation implementation, Simon et al. (2016)](https://doi.org/10.1016/j.cpc.2015.11.016)

## Using the workflows

Sochard's NRTL and UNIQUAC fits use ordinary, composition-dependent activities and separate binary adsorption data. UNIQUAC requires dimensionless molecular volume and surface parameters in component order (`--uniquac-volume R1 R2 --uniquac-surface Q1 Q2`). These equations may retain nonideal activity coefficients at vanishing total loading. [Sochard et al.](https://doi.org/10.1002/aic.12220)

The gBET example, Sochard residual checks and VEMC fitting equations are documented separately. [Generalized BET](gbet.md), [composition-dependent RAST](sochard.md), [virial excess mixing coefficients](vemc.md)

For generalized BET supply `--gbet-input` with the temperature-specific first-layer parameters and dew points at the evaluated gas compositions. For `RAST_DSL_SPD_aNRTL` supply the independent reference vacancy capacity using `--vacancy-capacity` (mol/kg). ABC and damped van Laar use binary calibration at the evaluation temperature. [Original models and applicability](literature-coverage.md)

Supply two pure isotherms at one temperature, component fugacities in bar and absolute loadings in mol/kg. RAST and calibrated generalized Langmuir also need separate binary data. Both generalized Langmuir variants require molecular area ratios, and CAMT needs the shared site capacity. The [CSV registry](../src/mixture_isotherms/data/workflows.csv) lists inputs, calibration, fitting choices and sources by ID.

Use `mixisobench workflows --format grouped` to browse the families or `mixisobench predict --workflow all` to select all numbered workflows. [Examples](../examples/synthetic/README.md) · [Site and energy models](coverage-extensions.md) · [Saved paper benchmarks](paper-benchmark.md)
