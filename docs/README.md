# Documentation

These pages show how to use MixIsoBench and give the equations and the sources of its models. Start with the [README](../README.md) for the installation and a first run. The [examples](../examples/README.md) give the input files for each kind of calculation.

## Folders

```text
docs/
├── README.md      this index
├── workflows.md   catalogue of all workflows by model family
├── guides/        use the workbench and the command line tool
├── models/        equations, inputs and source checks of each model
├── literature/    literature survey and source catalogue
└── assets/        logo and figures
```

The folders [guides](guides/README.md), [models](models/README.md) and [literature](literature/README.md) each have a README that lists their files.

## Use the workbench or the command line tool

| Document | What you find there |
| --- | --- |
| [Workbench](guides/workbench.md) | The workbench in your browser: how to start it, the input tables, AIF files, the views, the temperature fit and the heat of adsorption, and how to select a workflow without binary data. |
| [Composed workflows and the symmetry test](guides/composer.md) | A mixture model with a pure-component isotherm for each gas and a fitting procedure, the composed IDs, and the symmetry test of screening. |
| [Paper benchmark](guides/paper-benchmark.md) | How to rank, replay and verify the saved CO₂/CH₄ benchmark from its Supplementary Data 1 archive. |
| [Streamlit demo](../app/README.md) | A local Streamlit demo with the same workflow IDs: installation, the synthetic example, CSV uploads and its test. |

## Understand screening and the consensus

| Document | What you find there |
| --- | --- |
| [Thermodynamic consistency of mixture models](guides/thermodynamic-consistency.md) | Background on the spreading pressure and the Gibbs adsorption equation, the three consistency conditions, the stability and symmetry tests of screening, and screening with and without the symmetry test on three CO₂/N₂ data sets. |
| [Calibrated consensus](guides/calibrated-consensus.md) | The equations of the calibrated consensus, the reason why the NRMSE of the pure-component fit limit of screening is off by default, and the check on the measured CALF-20 example. |

## Find the equations and the source of a model

Each model note gives the equations, the inputs and the check against the source.

| Document | What you find there |
| --- | --- |
| [Binary adsorption models](workflows.md) | All workflows by model family, with the source paper of each model, the attributes across families and notes on the inputs. [`tools/render_catalog.py`](../tools/README.md) writes this file from the [workflow CSV](../src/mixture_isotherms/data/workflows.csv). |
| [Site and occupancy models](models/site-models.md) | 30 workflows: extended Langmuir, LRC, competitive Toth, BET, dual-site pairings (aligned, crossed, EES, sequential), size-corrected forms, multisite Langmuir, IAST with Sips and segregated models, and the Python interface. |
| [Wilkins workflow](models/wilkins.md) | Workflow 67 (`Wilkins_selected`): selection of the pure-component isotherm equations, site pairing, loading ranges for an unresolved pairing, pairing from binary calibration, and the F-200 example. |
| [RAST with Margules activities](models/rast-margules.md) | Workflows 55 and 62 (fitted spreading-pressure damping), 68 and 69 (composition-only activities) and 70 (damping from the pure saturation capacities). All five fit binary calibration data and compare both gas loadings at held-out data points. |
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
| [Multispace adsorption and cavity filling](models/multispace-and-cavity.md) | `MSAM_Jensen` and `Ustinov_cavity`: near-wall and outer-space adsorption with the BPL carbon example, and ordered filling in a zeolite cage with the N₂/Ar check on NaX. |
| [Workflows from the second literature search](models/literature-workflows.md) | 21 workflows: source equations, pure-component isotherm, check of the code and conventions. Also the workflows from the papers read later, and the papers that give no new workflow. |

## Prepare a formal (Lean) library

| Document | What you find there |
| --- | --- |
| [Formal model cards](../formal/README.md) | One card for each model with its workflows, sources, code locations and tests, the hand-written statements with their hypotheses, equations and properties, and the proposed Lean layout. |

## Use a specialist calculator

These calculators are not workflows in the library. Each calculator has its own inputs.

| Document | What you find there |
| --- | --- |
| [Grant–Manes](models/grant-manes.md) | Adsorption potential for vapour mixtures, its JSON input and the BPL carbon example. |
| [Wet activated carbon](models/wet-carbon.md) | The Okazaki model for solvent and water vapour, and its CSV inputs. |
| [Prehydrated 13X](models/prehydrated-13x.md) | CO₂ uptake on zeolite 13X with a known initial water loading. |
| [OFAST example](../examples/special/ofast/README.md) | OFAST for a flexible framework: the inputs of each phase and the stable phase of MIL-53(Al) with CO₂ and CH₄. |

## Read the literature survey

| Document | What you find there |
| --- | --- |
| [Coverage of mixture models](literature/README.md) | Overview of the survey: search and scope, which models have a numerical test, and where coverage is still limited. |
| [A century of binary gas adsorption](literature/century.md) | The 1926–2026 review and the second search of 1 December 2026: method, counts, how to choose a calculation, and open equations. |
| [Model coverage audit](literature/mixture-model-audit.md) | Which binary mixture models MixIsoBench covers, what the additional sources change, and the reasons to withhold a workflow. |
| [Source catalogue](literature/model-coverage.csv) | CSV, one row for each entry: year, primary source, role, treatment, related workflows and inputs. |
| [Papers of the second search](literature/second-search-screen.csv) | CSV, the papers of the second search: DOI, year, authors, title, how the search found it and whether it is in the catalogue. |
| [Title follow-up](literature/title-followup.csv) | CSV, 136 titles: the first check of the titles and the later equation checks. |
| [Hamid–Chen reference lists](literature/hamid-reference-screen.csv) | CSV, each reference position of the two 2024 Hamid–Chen papers with its role and DOI. |

## Change the workbench or the catalogue

| Document | What you find there |
| --- | --- |
| [Workbench source](../workbench/README.md) | The React source of the workbench: its folders, how the page loads the Python package, the development server and the build of the page. |
| [Tools](../tools/README.md) | `render_catalog.py`: writes the model index of the README and `workflows.md` from the workflow CSV, and checks that they agree with it. |

## Figures and logo

The folder [assets](assets) contains the logo (`mixisobench-logo.png`, `mixisobench-logo.svg`), the screenshot of the workbench (`workbench-overview.png`), the model-family figure (`model-families.svg`) and the attribute figure (`model-attributes.svg`). The README shows the screenshot. The README and the catalogue show the two figures.
