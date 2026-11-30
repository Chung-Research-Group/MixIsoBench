# Coverage of gas-mixture equilibrium models

The [literature catalogue](model-coverage.csv) contains 141 source records. For each source it gives the year, link, physical assumptions or required inputs, and the corresponding executable workflow where one exists. Several papers develop the same equation, and a single paper can describe several equations. Row counts therefore refer to sources.

The [100-year follow-up](century.md) adds missing numerical procedures, examples and source records.

## Search and scope

The survey targeted equilibrium adsorption of mixed gases and vapours on solids. Fifteen Crossref searches covered 30 November 1986 to 30 November 2026 and retained the first 40 relevance-ranked records per search. These returned 488 distinct records for rule-based title screening. Reference lists of 11 seed papers supplied 470 backward citation links to 358 distinct DOIs. Earlier foundational papers were included through citation tracing. Both 2024 Hamid–Chen reference lists were also screened in full, with 58 and 47 reference positions respectively. The [reference ledger](hamid-reference-screen.csv) identifies each position, its role and its DOI when supplied. These searches cover a broad range of formulations. Their results depend on indexing, search terms and citation coverage.

## What has a numerical test?

The [follow-up table for 136 titles](title-followup.csv) retains 40 cross-links to the source catalogue, 30 titles that warrant comparison of primary equations, and 66 whose phase, observable or contribution requires clarification. These counts describe the title search. Papers found by citation tracing enter the source catalogue separately.

- **Mixed-gas generalized BET** uses adsorption NRTL for the first layer and the incipient liquid composition for higher layers. Its inputs include the mixture dew pressure, composition of the incipient liquid, surface correction and first-layer parameters. An O₂/N₂ example on anatase at 78.2 K checks the implementation against the published calculation. Graph readings have finite precision. Supplied binary parameters may themselves have been fitted to mixture data. [Original gBET and SI](https://doi.org/10.1021/acs.iecr.4c00666)
- **Spreading-pressure-dependent RAST activity models** specify how nonideal mixing varies with spreading pressure. The ABC and damped van Laar equations allow a comparison using the same pure inputs and binary calibration states. The published spreading-pressure-dependent adsorption NRTL procedure additionally specifies an independent reference capacity. A one-temperature ABC fit identifies the combination A + BT. [ABC](https://doi.org/10.1002/aic.690470520), [damped van Laar](https://doi.org/10.1007/s10450-021-00324-w), [spreading-pressure-dependent adsorption NRTL](https://doi.org/10.1007/s10450-023-00414-x)
- **Mixture BET of Park et al.** gives the same component loadings as the registered one-site extended BET equation when first- and higher-layer constants match. Imposing its saturation-pressure relation changes the parameter constraints. It has a provenance entry without a second equation count. [Park et al.](https://doi.org/10.1252/jcej.15WE006)

## Where coverage is still limited

Ordinary NRTL and UNIQUAC use composition-dependent activities in Sochard's RAST treatment. They have separate executable IDs and use Toth pure fits. UNIQUAC requires independent molecular surface and volume parameters. An earlier benchmark by Mitchell and LeVan used trace binary adsorption to calibrate virial corrections and reserved the rest of the composition range for testing. [Sochard et al.](https://doi.org/10.1002/aic.12220), [Mitchell and LeVan](https://doi.org/10.1021/ie500765r)

Pore-resolved local IAST needs a pore-size distribution and pure adsorption kernels. A multicomponent potential theory requires a fluid equation of state and adsorption potentials. The heterogeneous vacancy model of Ding and Bhatia was developed for carbon slit pores. MR-HEL also has a separate literature entry. Its exact numerical formulation still needs verification. [Local IAST](https://doi.org/10.1021/la990785q), [potential theory](https://doi.org/10.1006/jcis.1998.5424), [heterogeneous vacancy model](https://doi.org/10.1002/aic.690480911), [MR-HEL](https://doi.org/10.1006/jcis.2002.8546)

The source survey, a runnable implementation and a full operating-range benchmark answer separate questions. A model receives an operating-range score only when suitable physical inputs, calibration data and comparable reference loadings are available across the evaluated conditions.
