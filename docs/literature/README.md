# Coverage of gas-mixture equilibrium models

This folder records the literature that the workflows come from, and the models that are not workflows.

| File | Content |
| --- | --- |
| [model-coverage.csv](model-coverage.csv) | The source catalogue: for each entry, the source, physical assumptions, required data and related workflows. A single paper can describe several equations, and several papers can use the same equation. |
| [century.md](century.md) | The two searches of 1926–2026, the workflows that came from them, a guide to the choice of a calculation, and the open equations. |
| [mixture-model-audit.md](mixture-model-audit.md) | The source audit that followed the first century search, and the reasons to withhold a workflow. |
| [title-followup.csv](title-followup.csv) | The first check of the titles and the later equation checks for 136 titles. Papers found by citation tracing also enter the source catalogue. |
| [hamid-reference-screen.csv](hamid-reference-screen.csv) | The reference lists of the two 2024 Hamid–Chen papers: each position, its role and its DOI when supplied. |
| [second-search-screen.csv](second-search-screen.csv) | The 428 titles of the [second search](century.md#second-search-1-december-2026) and which of them are in the catalogue. |

The [RAST–Margules comparison](../models/rast-margules.md) identifies five executable workflows and the evidence for each.

## Search and scope

The first survey targeted the equilibrium adsorption of mixed gases and vapours on solids. Fifteen Crossref searches covered 30 November 1986 to 30 November 2026 and kept the first 40 relevance-ranked records per search. They returned 488 distinct records for a rule-based check of the titles. The reference lists of 11 seed papers gave 470 backward citation links to 358 distinct DOIs. Citation tracing added earlier foundational papers. The two 2024 Hamid–Chen reference lists were also checked in full, with 58 and 47 reference positions. These searches cover a broad range of formulations. Their results depend on indexing, search terms and citation coverage.

## What has a numerical test?

- **Ustinov's ordered zeolite cavities.** The gas pair shares a sequence of localization centres. The nine-condition N₂/Ar comparison on NaX at 160 K checks the predicted selectivity against the published model curve. [Ustinov et al., 2001](https://doi.org/10.1023/A:1009561830576) · [Implementation checks](../../tests/test_ustinov_cavity.py)
- **Multispace adsorption.** Jensen et al. extend the near-wall and outer-space model to multiple temperatures. The BPL carbon example records pure-loading and ethane/methane selectivity readbacks separately. [Jensen et al., 1997](https://doi.org/10.1021/la951510n) · [BPL source comparison](../../examples/special/msam/)
- **Flexible-framework phase selection.** The OFAST calculator compares the osmotic potentials of rigid phases evaluated with IAST. The MIL-53(Al) example checks the order of phase transitions and their sensitivity to the host volume difference. [OFAST example](../../examples/special/ofast/)
- **Mixed-gas generalized BET** uses adsorption NRTL for the first layer and the incipient liquid composition for the higher layers. An O₂/N₂ example on anatase checks the implementation against the published calculation. [Equations, inputs and limits](../models/gbet.md) · [Original gBET and SI](https://doi.org/10.1021/acs.iecr.4c00666)
- **Spreading-pressure-dependent RAST activity coefficient models** specify how nonideal mixing changes with spreading pressure. The ABC and damped van Laar equations permit a comparison with the same pure-component inputs and binary calibration data points. The published spreading-pressure-dependent adsorption NRTL procedure also specifies an independent reference capacity. [ABC](https://doi.org/10.1002/aic.690470520), [damped van Laar](https://doi.org/10.1007/s10450-021-00324-w), [spreading-pressure-dependent adsorption NRTL](https://doi.org/10.1007/s10450-023-00414-x)
- **Mixture BET of Park et al.** gives the same component loadings as the one-site extended BET equation of the library when the first- and higher-layer constants are the same. Its saturation-pressure relation changes the parameter constraints. It has a provenance entry but does not count as a second equation. [Park et al.](https://doi.org/10.1252/jcej.15WE006)

## Where coverage is still limited

Pore-resolved local IAST needs a pore-size distribution and pure adsorption kernels. A multicomponent potential theory needs a fluid equation of state and adsorption potentials. Ding and Bhatia developed their heterogeneous vacancy model for carbon slit pores. MR-HEL also has a separate literature entry; its exact numerical formulation needs verification. [Local IAST](https://doi.org/10.1021/la990785q), [potential theory](https://doi.org/10.1006/jcis.1998.5424), [heterogeneous vacancy model](https://doi.org/10.1002/aic.690480911), [MR-HEL](https://doi.org/10.1006/jcis.2002.8546)

The [audit](mixture-model-audit.md) gives the other models that are literature only. A source survey, a runnable implementation and a full operating-range benchmark answer separate questions. A model gets an operating-range score only when suitable physical inputs, calibration data and comparable reference loadings are available across the evaluated conditions.
