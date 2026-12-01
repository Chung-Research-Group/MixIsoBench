# A century of binary gas adsorption

This review gives two literature searches of 1926–2026, a guide to the choice of a calculation, and the measurements, software and equations that are not workflows.

## First search

The first search, in December 2026, divided 1926–2026 into eight date intervals. It used three Crossref queries per interval, with 35 hits per query. It also used citation tracing from the [Langmuir centennial review](https://doi.org/10.1021/acs.langmuir.9b00154) and a check against the existing source catalogue. The 773 distinct hits included work on other phases and observables. The 40 papers that were read closely included 22 DOIs that were not in the previous 119 source records. The [combined source catalogue](model-coverage.csv) gives the physical assumptions, the evidence and the implemented workflows. The coverage depends on indexing and on access to the primary equations.

The search was relevance-ranked and capped per query. A follow-up checked the named activity equations and their loading dependence against the primary papers. It found that two composition-only Margules calculations and a different way to fit the damped model were missing. These are now workflows 68, 69 and 70; see the [Margules comparison](../models/rast-margules.md). The [audit across model families](mixture-model-audit.md) gives the other results of the follow-up.

## Second search, 1 December 2026

The second search used other search terms and a larger limit, and it checked a list of known models by name.

| Step | Method | Result |
| --- | --- | --- |
| Known sources | 90 Crossref queries by author and title for models in textbooks and reviews | Bibliographic records for the sources that the repository did not have |
| Date search | Nine date intervals from 1926 to 2026, eight queries for each interval, 60 hits for each query | 3962 distinct hits; 417 passed a title rule; 303 of these were not in the repository |
| Citation tracing | Reference lists of 22 papers (reviews, comparisons and model papers) | 452 distinct cited DOIs; 155 passed the title rule and were not in the repository |

The title rule keeps a title that names adsorption, a mixture and a model, a prediction or an equilibrium. The [list of the 428 screened titles](second-search-screen.csv) shows which titles are now in the catalogue. The titles that are not in the catalogue are liquid-phase, kinetic, simulation and measurement papers, and papers that were not examined further. The eight queries were: adsorption of gas mixtures theory; prediction of binary adsorption equilibria from single gas isotherms; mixed gas adsorption isotherm equation; multicomponent adsorption equilibria model zeolite activated carbon; coadsorption binary mixture isotherm model; adsorbed solution theory activity coefficients spreading pressure; adsorption mixtures heterogeneous surface lattice statistical thermodynamics; binary vapor adsorption equilibrium potential theory Dubinin.

The catalogue increased from 160 to 255 source records. Most of the new records are from before 2000.

| New records | Number | Examples |
| --- | ---: | --- |
| Theory and experiment from 1926 to 1953 | 9 | Palmer (1926), the full paper of Hill (1946), Broughton, Kemball–Rideal–Guggenheim, Tompkins–Young, Glueckauf |
| Mixture models without a workflow at the time of the search | 40 | Kidnay–Myers (now `KidnayMyers`), Bering–Serpinskii, Payne–Sturdevant–Leland, Lee–O'Connell, Ruthven–Wong (now `Ruthven_generalized`), Nitta (1991) (now `Nitta_mobile`), Myers–Prausnitz–Dubinin |
| Tests, data and reviews | 35 | Danner–Wenzel, Reich et al., Talu (1998), Murthi–Snurr, Chen–Sholl |
| Explicit or fast solutions of IAST, and pure inputs | 8 | FastIAS, Frey–Rodrigues, Tarafder–Mazzotti, UNILAN |
| Other | 3 | Vacancy solution improvements, two CO₂ isotherms that depend on water |

The search gave 27 workflows.

- Six came from the first reading: `IAST_U` and the five [two-dimensional equations of state](../models/surface-eos.md) of Zhou et al. The surface equations of state are a new family, because the registry had no model of a mobile adsorbed phase.
- The papers of 34 records were then read in full. They gave 21 workflows: 17 use pure isotherms only and 4 also use binary data. The [model note](../models/literature-workflows.md) lists them with the equations of each source, the check of the code and the conventions that the source does not fix. It also lists the papers that gave no workflow.

These checks are open:

- For 21 of the new records the catalogue states that the paper was not read or that its equations were not checked.
- These papers were not read because there was no access. Each can give a model or change a record: Martinez and Basmadjian ([1996](https://doi.org/10.1016/S0009-2509(96)80004-2)), Moon and Tien ([1988](https://doi.org/10.1016/0009-2509(88)80050-2)), Nakahara ([1986](https://doi.org/10.1016/0009-2509(86)87126-3)), John et al. ([1979](https://doi.org/10.1016/0008-6223(79)90039-3)), Tolmachev et al. ([1984](https://doi.org/10.1016/0008-6223(84)90020-4)), Webster and Drago ([1999](https://doi.org/10.1016/S1387-1811(99)00149-3)), Rudziński et al. ([1995](https://doi.org/10.1016/0009-2509(95)00100-J)), Jaroniec and Rudziński ([1975](https://doi.org/10.1016/0039-6028(75)90093-X)), Jaroniec ([1977](https://doi.org/10.1039/F29777300933)), Garbacz et al. ([1982](https://doi.org/10.1016/0040-6090(82)90033-5)), Kruk et al. ([1995](https://doi.org/10.1016/0039-6028(95)00681-8)), Dunne et al. ([2003](https://doi.org/10.1016/S0009-2614(03)01175-8)), Dávila et al. ([2009](https://doi.org/10.1016/j.cplett.2009.07.031)), Ye et al. ([2003](https://doi.org/10.1016/S0008-6223(03)00328-2)), Ilić et al. ([2010](https://doi.org/10.1016/j.chroma.2010.02.006)), Lee and O'Connell ([1972](https://doi.org/10.1016/0021-9797(72)90365-7)), O'Brien and Myers ([1984](https://doi.org/10.1039/F19848001467)), Kemball et al. ([1948](https://doi.org/10.1039/TF9484400948)), Tompkins and Young ([1951](https://doi.org/10.1039/TF9514700088)), Glueckauf ([1953](https://doi.org/10.1039/TF9534901066)), Liedy and Schlünder ([1988](https://doi.org/10.1002/bbpc.198800002)), Gamba et al. ([1990](https://doi.org/10.1002/aic.690361115), from page 1738), Lavanchy et al. ([1996](https://doi.org/10.1177/026361749601300610)) and Stoeckli et al. ([1997](https://doi.org/10.1177/026361749701500904)).
- The 1956 paper of Schay on the Langmuir adsorption of gas mixtures has no Crossref record. It is not in the catalogue.
- The second search used Crossref only. A search in a second database was not made.
- Four papers that were read need inputs that the pure isotherms do not give: saturation pressures, structural inputs or constants of the gases. They are possible workflows with supplied inputs. See [Papers that give no new workflow](../models/literature-workflows.md#papers-that-give-no-new-workflow).

## Choosing a calculation

| Available information | Workflow | What the comparison changes |
|---|---|---|
| Two pure isotherms and a shared site capacity | `CAMT_AM`, `CAMT_GM` | Only the estimate of the unlike lateral interaction. [Kundu et al., Eqs. 25–26](https://doi.org/10.1039/C9SC03008E) · [Equations and inputs](../models/camt-vsm-anrtl.md) |
| Two pure isotherms and separate binary calibration at the same temperature | `RAST_DSL_Margules3` | Fits two directional Margules constants and one spreading-pressure coefficient. Compare it with the symmetric ABC and damped van Laar forms on states withheld from the fit. [Krishna & van Baten](https://doi.org/10.1021/acsomega.0c04491) · [Margules comparison](../models/rast-margules.md) |
| Unary curves, site populations, group occupancies and energy contrasts | `Nitta_heterogeneous` | Resolves how molecular groups occupy different site types. [Nitta et al., Part II](https://doi.org/10.1252/jcej.17.45) · [Inputs and example](../models/zeolite-models.md) |
| Unary curves, accessible cage density and two effective molecular volumes relative to a cage | `Ruthven_cage` | Adds the probabilities of the populations that fit inside each cage. [Theory](https://doi.org/10.1016/0009-2509(77)80004-3) · [5A experiments](https://doi.org/10.1002/aic.690220419) · [Inputs and example](../models/zeolite-models.md) |
| Two dry pure-gas isotherms | `SipsHenry_dry` | A competitive Sips term and an additive Henry term for each gas. [Dilipkumar et al.](https://doi.org/10.1016/j.ces.2025.121663) · [Equations and limits](../models/sips-henry.md) |
| Two pure isotherms with one curved region each | `IAST_U` | IAST with the UNILAN pure isotherm: a Langmuir isotherm with a uniform distribution of adsorption energy. It has a Henry limit and three parameters. [Honig & Reyerson](https://doi.org/10.1021/j150493a027) · [Richter et al.](https://doi.org/10.1016/0009-2509(89)80003-X) |
| Two pure isotherms; a mobile adsorbed film is a possible description | `EOS2D_vdW`, `EOS2D_Eyring`, `EOS2D_ZGR`, `EOS2D_SRK`, `EOS2D_PR` | A two-dimensional equation of state gives the mixture from the pure covolumes and attractions, without sites or reference states. [Zhou et al.](https://doi.org/10.1021/ie00029a026) · [Equations and limits](../models/surface-eos.md) |
| Two pure isotherms; an explicit or fast IAST calculation | `IAST_OM`, `IAST_explicit_FR`, `IAST_explicit_TM`, `IAST_F` | IAST without a numerical search for the spreading pressure, or with a fast iteration. Each workflow needs its own pure isotherm. [O'Brien & Myers](https://doi.org/10.1021/i200031a049) · [Frey & Rodrigues](https://doi.org/10.1002/aic.690400121) · [Tarafder & Mazzotti](https://doi.org/10.1002/ceat.201100274) · [Equations and limits](../models/literature-workflows.md) |
| Two pure isotherms; hard discs of different size are a possible description | `Franses_SPT`, `Nitta_mobile` | Scaled-particle theory gives the mixture from the disc areas. `Nitta_mobile` adds attraction and four energy patches. [Franses et al.](https://doi.org/10.1021/la00008a050) · [Nitta et al.](https://doi.org/10.1252/jcej.24.312) · [Equations and limits](../models/literature-workflows.md) |
| Two pure vapour isotherms with multilayers | `Huttig_mixture`, `Huttig_layerwise`, `Jovanovic_multilayer`, `Jaroniec_associates` | Multilayer mixture equations without the pole of the BET equation at the saturation fugacity. [Jabłoński & Paderewski](https://doi.org/10.1007/BF00901833) · [Jabłoński](https://doi.org/10.1007/BF00810002) · [Jaroniec](https://doi.org/10.1007/BF01638300) · [Equations and limits](../models/literature-workflows.md) |
| Two pure isotherms and binary calibration; early correlations | `Masukawa`, `Lee_lattice`, `RAST_Hildebrand`, `IAST_modified_Gamba` | One or two constants from binary data. Each has a stated limit. [Limits](../models/literature-workflows.md) |
| Two monotone pure monolayer isotherms | `Cook_Basmadjian` | Uses the two pure pressures at equal adsorbed loading. [Cook & Basmadjian](https://doi.org/10.1002/cjce.5450430208) · [Implementation](../models/equal-loading.md) |

## Measurements, related software and open equations

Markham and Benton compared mixture measurements with predictions from pure curves. On silica, the addition of CO₂ could increase the uptake of O₂ or CO above its pure value at the same partial pressure. Common-site Langmuir cannot represent that increase. The source catalogue includes early mixed-vapour experiments, input theories and later experimental checks. [1931 experiments](https://doi.org/10.1021/ja01353a013)

Three specialist calculations require additional information about the adsorbent or fluid.

- Given the initial water fraction of zeolite 13X, the [prehydrated 13X calculator](../prehydrated-13x.md) returns the CO₂ uptake. The water loading is an input. [13X study](https://doi.org/10.1021/acs.iecr.6c01757)
- For solvent and water vapour on activated carbon, the [Okazaki model](../models/wet-carbon.md) predicts both loadings from the capillary state, wet area and independent liquid-phase data on the selected adsorption or desorption branch. [Okazaki et al.](https://doi.org/10.1252/jcej.11.209)
- Grant and Manes predict vapour mixture loading from a common adsorption characteristic curve, saturation fugacities and volume data. A [worked ethane/ethylene example](../models/grant-manes.md) gives the pure-component properties and compares against measured binary adsorption on BPL carbon. [Grant & Manes](https://doi.org/10.1021/i160020a010)

| Additional source | Treatment |
|---|---|
| Gonzalez–Holland finite layers | The paper reports a bilayer mixture model. The 1970 paper was not read, and the finite-layer equations are not implemented. For the limit of an infinite number of layers, see `Huttig_mixture` in the [model note](../models/literature-workflows.md). [1970 paper](https://doi.org/10.1002/aic.690160506) · [1981 paper](https://doi.org/10.1007/BF00901833) |
| Zhou's MISC | In the source catalogue. The subcritical and supercritical branches use different adsorption mechanisms. A reproduction needs the full component equations and the interaction and packing inputs. [MISC](https://doi.org/10.1016/j.ces.2004.11.058) |
| Heterogeneous monolayers and joint energy distributions | The pure curves constrain the distribution of adsorption energies of each gas. The correlation between the binding energies of the two species on a given site needs a specified joint distribution. Only then does this construction give a testable mixture prediction. [Hoory & Prausnitz](https://doi.org/10.1016/0009-2509(67)80166-0) · [Jaroniec](https://doi.org/10.1016/0021-9797(77)90004-2) |
| Humid flue gas and CALF-20 | Not implemented. The humid CALF-20 model needs a separate implementation, checked against the source. See [Humid mixtures](../models/sips-henry.md#humid-mixtures). [13X flue gas](https://doi.org/10.1021/acs.jpcc.8b02071) · [CALF-20](https://doi.org/10.1016/j.ces.2025.121663) |

Earlier software does parts of the same work. RUPTURA and AIM combine isotherm fitting, mixture prediction and breakthrough calculations. pyRAST implements several nonideal adsorbed-solution closures, including Margules. These are relevant comparisons for implementations and tools. A prediction from the same equation and parameters in another package does not give independent evidence to the consensus. [RUPTURA](https://doi.org/10.1080/08927022.2023.2202757) · [AIM](https://doi.org/10.1016/j.cpc.2025.109944) · [pyRAST](https://pyrast.readthedocs.io/en/stable/reference/activity_coefficients.html)
