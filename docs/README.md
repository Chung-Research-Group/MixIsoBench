# Documentation

Start with the [README](../README.md) for installation and a first run. The [examples](../examples/README.md) give input files for each kind of calculation.

## Use the package

| Document | What you find there |
| --- | --- |
| [Workbench](workbench.md) | The browser app: how to start it, the input tables, AIF files, the views, the temperature fit and the heat of adsorption, and how to select a workflow without binary data. |
| [Binary adsorption models](workflows.md) | All workflows by model family, with the source paper of each model, the attributes across families and notes on the inputs. `tools/render_catalog.py` writes this file from the [workflow CSV](../src/mixture_isotherms/data/workflows.csv). |
| [Paper benchmark](paper-benchmark.md) | How to rank, replay and verify the saved CO₂/CH₄ benchmark from its Supplementary Data 1 archive. |
| [Prehydrated 13X](prehydrated-13x.md) | Specialist calculator: CO₂ uptake on zeolite 13X with a known initial water loading. |
| [Streamlit app](../app/README.md) | A local Streamlit app with the same workflow IDs: installation, the synthetic example, CSV uploads and its test. |

## Model notes

Each note gives the equations, the inputs and the check against the source.

| Document | What you find there |
| --- | --- |
| [Thermodynamic consistency of mixture models](thermodynamic-consistency.md) | Background on the spreading pressure and the Gibbs adsorption equation, the three consistency conditions, the tests of the screen, and the first and second screen on three CO2/N2 data sets. |
| [Composed workflows and the symmetry test](composer.md) | A pure isotherm for each gas with a mixture rule and a fit, the composed IDs, and the test of the Gibbs adsorption equation in the screen. |
| [Site and occupancy models](models/site-models.md) | 30 workflows: extended Langmuir, LRC, competitive Toth, BET, dual-site pairings (aligned, crossed, EES, sequential), size-corrected forms, multisite Langmuir, IAST with Sips and segregated models, and the Python interface. |
| [Wilkins workflow](models/wilkins.md) | Workflow 67 (`Wilkins_selected`): selection of the pure forms, site pairing, loading ranges for an unresolved pairing, pairing from binary calibration, and the F-200 example. |
| [RAST with Margules activities](models/rast-margules.md) | Workflows 55 and 62 (fitted spreading-pressure damping), 68 and 69 (composition-only activities) and 70 (damping from the pure saturation capacities). All five fit binary calibration data and compare both gas loadings at held-out states. |
| [RAST with ordinary NRTL or UNIQUAC](models/sochard.md) | The two Sochard workflows: inputs, binary fit, parameter bounds and numerical checks. |
| [Virial excess mixing coefficients](models/vemc.md) | `VEMC_T`: binary calibration, the solver and the numerical validation, with one open literature check. |
| [CAMT and VSM–aNRTL](models/camt-vsm-anrtl.md) | Co-adsorption mean-field theory with its site capacity, and the vacancy solution model with adsorption NRTL, with the sign of the published parameter. |
| [Generalized BET](models/gbet.md) | `gBET_VLE`: dew-point inputs, area ratios, equations and the anatase example. |
| [Heterogeneous surfaces](models/heterogeneous-surfaces.md) | `AHEL_uniform` and `HIAS_binomial`: equations, fits and tests. |
| [Multiregion Langmuir](models/multiregion.md) | `MREL` and `MR_MSL`: equations and Python examples. |
| [Extended Sips–Henry](models/sips-henry.md) | `SipsHenry_dry` for dry gases, and the inputs that a humid CALF-20 or 13X calculation would need. |
| [Cook–Basmadjian](models/equal-loading.md) | The equal-loading construction from pure gas pressures and its check against Danner's worked example. |
| [Two-dimensional equations of state](models/surface-eos.md) | The `EOS2D` workflows: equations, inputs, fit, checks and limits. |
| [Zeolite models](models/zeolite-models.md) | `Nitta_heterogeneous` and `Ruthven_cage`: structural inputs in a `--model-inputs` JSON file, fit and the 5A examples. |
| [Workflows from the second literature search](models/literature-workflows.md) | 21 workflows: source equations, pure isotherm, check of the code and conventions. Also the papers that give no new workflow. |
| [Grant–Manes](models/grant-manes.md) | Specialist calculator: adsorption potential for vapour mixtures, its JSON input and the BPL carbon example. |
| [Wet activated carbon](models/wet-carbon.md) | Specialist calculator: the Okazaki model for solvent and water vapour, and its CSV inputs. |

## Literature survey

| Document | What you find there |
| --- | --- |
| [Coverage of mixture models](literature/README.md) | Overview of the survey: search and scope, which models have a numerical test, and where coverage is still limited. |
| [A century of binary gas adsorption](literature/century.md) | The 1926–2026 review and the second search of 1 December 2026: method, counts, how to choose a calculation, and open equations. |
| [Model coverage audit](literature/mixture-model-audit.md) | Which binary mixture models MixIsoBench covers, what the additional sources change, and the reasons to withhold a workflow. |
| [Source catalogue](literature/model-coverage.csv) | CSV, one row for each entry: year, primary source, role, treatment, related workflows and inputs. |
| [Second search screen](literature/second-search-screen.csv) | CSV, the papers of the second search: DOI, year, authors, title, how the search found it and whether it is in the catalogue. |
| [Title follow-up](literature/title-followup.csv) | CSV, 136 titles: the title screen and the later equation checks. |
| [Hamid–Chen reference screen](literature/hamid-reference-screen.csv) | CSV, each reference position of the two 2024 Hamid–Chen papers with its role and DOI. |

The folder [assets](assets) contains the logo (`mixisobench-logo.png`, `mixisobench-logo.svg`) and the model-family figure (`model-families.svg`).
