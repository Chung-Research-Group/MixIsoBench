# Model notes

Each note gives the equations, the inputs and the check against the source for one model or a group of workflows. The [workflow catalogue](../workflows.md) lists all workflows by model family and links to these notes.

## Workflows of the library

| File | Content |
| --- | --- |
| [site-models.md](site-models.md) | 30 workflows: extended Langmuir, LRC, competitive Toth, BET, dual-site pairings (aligned, crossed, EES, sequential), size-corrected forms, multisite Langmuir, IAST with Sips and segregated models, and the Python interface. |
| [wilkins.md](wilkins.md) | Workflow 67 (`Wilkins_selected`): selection of the pure-component isotherm equations, site pairing, loading ranges for an unresolved pairing, pairing from binary calibration, and the F-200 example. |
| [rast-margules.md](rast-margules.md) | RAST with Margules activities. Workflows 55 and 62 (fitted spreading-pressure damping), 68 and 69 (composition-only activities) and 70 (damping from the pure saturation capacities). All five fit binary calibration data and compare both gas loadings at validation data points. |
| [sochard.md](sochard.md) | RAST with ordinary NRTL or UNIQUAC. The two Sochard workflows: inputs, binary fit, parameter bounds and numerical checks. |
| [vemc.md](vemc.md) | Virial excess mixing coefficients. `VEMC_T`: binary calibration, the solver and the numerical validation, with one open literature check. |
| [camt-vsm-anrtl.md](camt-vsm-anrtl.md) | Co-adsorption mean-field theory with its site capacity, and the vacancy solution model with adsorption NRTL, with the sign of the published parameter. |
| [gbet.md](gbet.md) | Generalized BET. `gBET_VLE`: dew-point inputs, area ratios, equations and the anatase example. |
| [heterogeneous-surfaces.md](heterogeneous-surfaces.md) | `AHEL_uniform` and `HIAS_binomial`: equations, fits and tests. |
| [multiregion.md](multiregion.md) | Multiregion Langmuir. `MREL` and `MR_MSL`: equations and Python examples. |
| [sips-henry.md](sips-henry.md) | Extended Sips–Henry. `SipsHenry_dry` for dry gases, and the inputs that a humid CALF-20 or 13X calculation would need. |
| [equal-loading.md](equal-loading.md) | Cook–Basmadjian. The equal-loading construction from pure gas pressures and its check against Danner's worked example. |
| [surface-eos.md](surface-eos.md) | Two-dimensional equations of state. The `EOS2D` workflows: equations, inputs, fit, checks and limits. |
| [zeolite-models.md](zeolite-models.md) | `Nitta_heterogeneous` and `Ruthven_cage`: structural inputs in a `--model-inputs` JSON file, fit and the 5A examples. |
| [multispace-and-cavity.md](multispace-and-cavity.md) | `MSAM_Jensen` and `Ustinov_cavity`: near-wall and outer-space adsorption with the BPL carbon example, and ordered filling in a zeolite cage with the N₂/Ar check on NaX. |
| [literature-workflows.md](literature-workflows.md) | 21 workflows from the second literature search: source equations, pure-component isotherm, check of the code and conventions. Also the workflows from the papers read later, and the papers that give no new workflow. |

## Specialist calculators

These calculators are not workflows in the library. Each calculator has its own inputs.

| File | Content |
| --- | --- |
| [grant-manes.md](grant-manes.md) | `mixture_isotherms.calculators.grant_manes`: adsorption potential for vapour mixtures, its JSON input and the BPL carbon example. |
| [wet-carbon.md](wet-carbon.md) | `mixture_isotherms.calculators.okazaki`: the Okazaki model for solvent and water vapour on activated carbon, and its CSV inputs. |
| [prehydrated-13x.md](prehydrated-13x.md) | `mixture_isotherms.calculators.prehydrated_13x`: CO₂ uptake on zeolite 13X with a known initial water loading. |

The fourth calculator, OFAST for flexible frameworks (`mixture_isotherms.calculators.ofast`), has no note. The [OFAST example](../../examples/special/ofast/README.md) gives its inputs and outputs.
