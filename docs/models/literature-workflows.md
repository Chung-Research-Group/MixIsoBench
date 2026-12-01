# Workflows from the second literature search

This note covers the 21 workflows that came from the [second search of the literature](../literature/century.md#second-search-1-december-2026), and the two workflows with the Manz–Delgass isotherm (2026), which came later. Of the 21, seventeen use pure isotherms only. Four also use binary data; their rows are marked **Binary data**. Each row gives the source and its equations, the pure isotherm, the check of the code against the source, and the conventions or limits that the source does not fix. The docstring of each module gives the equations.

Fugacity is in bar and loading in mol/kg in all workflows. A workflow that has no solution at a state gives no result for that state.

## Ideal adsorbed solution with other pure isotherms or solutions

These workflows use the mixture rule of Myers and Prausnitz. They have the same model form as the other IAST workflows.

| Workflow | Source and equations | Pure isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `IAST_OM` | [O'Brien and Myers (1985)](https://doi.org/10.1021/i200031a049), eqs 3 to 33; [1988](https://doi.org/10.1021/ie00083a021), eqs 28 to 38 | O'Brien–Myers: Langmuir with a second term for the variance of the energy | Table II of the 1985 paper and Table III of [Moon and Tien](https://doi.org/10.1021/ie00070a019) | The fit keeps the variance at or below 4, where the isotherm increases with pressure. The iteration fails for a capacity ratio above about 40. |
| `IAST_F` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1 to 5 and 14 | Freundlich | Printed equations; equal to the numerical IAST solution | No Henry limit. The exponent is between 0.01 and 1. |
| `IAST_VSM` | [Kaul (1984)](https://doi.org/10.1021/i200027a014), eq 4 and eqs 5 to 8 | Vacancy solution isotherm with Wilson coefficients | Printed equations term by term | The pure fit is that of `VST_Wilson_original`. |
| `IAST_explicit_FR` | [Frey and Rodrigues (1994)](https://doi.org/10.1002/aic.690400121), eqs 6 to 9 | Eq 9 of the paper, three constants | Equal to the numerical IAST solution for the same pure isotherms | The pure isotherm does not saturate. A state above the limit pressure of eq 7 has no solution. |
| `IAST_explicit_TM` | [Tarafder and Mazzotti (2012)](https://doi.org/10.1002/ceat.201100274), eqs 22 to 25 | Quadratic for one gas, Langmuir for the other, one saturation constant | Equal to the numerical IAST solution for the same pure isotherms | The capacity ratio is two. The fit tries the two assignments of the gases and keeps the better one. The paper is written for liquid concentrations. |
| `Franses_MLIAS` | [Franses et al. (1995)](https://doi.org/10.1021/la00008a050), eqs 40 to 47 | Scaled-particle isotherm of hard discs, eq 40 | Printed equations term by term | The paper treats two solutes at a fluid interface. |
| `IAST_MD`, `IAST_MD2` | [Manz and Delgass (2026)](https://doi.org/10.1021/acsomega.5c13463), eqs 11, 20, 42 and 43 to 49 | Manz–Delgass, one or two site groups | Eq 20 against the sum of the site states; limits eqs 21 to 23, 26, 27 and 70 | The paper treats one gas. The fit maximizes the fitscore of the paper; m is at most 50. [Model note](manz-delgass.md) |

The Padé approximation of Frey and Rodrigues for Langmuir isotherms (eq 18) is in `frey_rodrigues.py`. It reproduces the column "1/2 Padé" of Table 1 of the paper. It is not a workflow, because `IAST_L` gives the exact solution and the approximation has no solution at some states.

## Mobile adsorbed phase

| Workflow | Source and equations | Pure isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `Franses_SPT` | [Franses et al. (1995)](https://doi.org/10.1021/la00008a050), eqs 12 to 17 | Scaled-particle isotherm of hard discs | Printed equations; the conditions of Figure 6; reciprocal loadings | The ratio of the disc areas is the inverse ratio of the fitted capacities (eq 17). No attraction. |
| `Nitta_mobile` | [Nitta et al. (1991)](https://doi.org/10.1252/jcej.24.312), eqs 10, 19, 29, 31 and 36, Table 1 | Hard discs with van der Waals attraction on four energy patches | Printed equations; the parameters of Table 2 against the binary data of Table 3; reciprocal loadings | The paper takes the attraction from the Lennard-Jones depth and fits two energy parameters at three temperatures. The workflow fits the attraction at one temperature, and the cross constant k12 is zero. |

## Equal loading

| Workflow | Source and equations | Pure isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `KidnayMyers` | [Kidnay and Myers (1966)](https://doi.org/10.1002/aic.690120525), eqs 3 to 9 | Dual-site Langmuir | Printed equations; equal to IAST for isotherms shifted along log pressure | The paper uses graphs of the pure isotherms. For other isotherms the loadings are not reciprocal. |
| `Masukawa` | [Masukawa and Kobayashi (1968)](https://doi.org/10.1002/aic.690140512), eqs 7, 12a, 13a and 14 | Toth, exponent at most one | Eqs 5 and 6 and eqs 21 and 22 of the paper, with energies that depend on coverage | **Binary data.** One size ratio. The paper takes the function Ξ from a plot of mixture data. The workflow calculates Ξ from the pure isotherms: N\* Ξ′(N\*) = [ψ₁(N\*) − ψ₂(αN\*)]/N\* − (1 − α). This relation follows from eqs 5a, 6a and 7 and is not printed in the paper. A state near the saturation of one gas can have no solution. |

## Sites, layers and cages

| Workflow | Source and equations | Pure isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `Jovanovic_mixture` | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002), eq 10 | Jovanović, q = q_m[1 − exp(−a f)] | Printed eqs 9 and 10; IAST of the two pure isotherms for one capacity | Independent capacities. The paper has no numerical example. |
| `Jovanovic_multilayer` | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002), eq 14 | Jovanović with the factor exp(b f) | Printed eq 14 | With one capacity the loadings are reciprocal only if a₁b₂ = a₂b₁. |
| `Huttig_mixture` | [Jabłoński and Paderewski (1981)](https://doi.org/10.1007/BF00901833), eq 13 | Hüttig, q = q_m a f (1 + b f)/(1 + a f) | Printed eqs 7 to 13 | The paper states that eq 13 is the Gonzalez–Holland equation for an infinite number of layers. With b = 0 the workflow is `EL_free`. |
| `Huttig_layerwise` | [Jabłoński and Paderewski (1981)](https://doi.org/10.1007/BF00901833), eq 11 | Hüttig | Printed eqs 7 to 11 | The same total loading as `Huttig_mixture`, divided differently between the gases. |
| `Jaroniec_associates` | [Jaroniec (1978)](https://doi.org/10.1007/BF01638300), eqs 3 and 12 to 21, closure eq 28 | Single and double associates, eq 21 | Total coverage of eq 29 | The paper prints the total coverage. The workflow takes each loading from the derivative of the partition function. The two gases have one monolayer capacity. |
| `HEL_matched_U` | [Marczewski et al. (1989)](https://doi.org/10.1007/BF00809278), eqs 5 to 12 | UNILAN | Printed integral of eq 11; the Langmuir mixture for zero widths | The paper leaves the energy distribution open. The workflow uses the uniform distribution of the UNILAN isotherm. |
| `Ruthven_generalized` | [Ruthven and Wong (1985)](https://doi.org/10.1021/i100017a005), eqs 1 and 3 to 7 | Generalized statistical isotherm, eq 5 | Crossing point of Figure 4 of the paper | The code corrects two misprints of eq 7; [Rota et al. (1988)](https://doi.org/10.1021/ie00077a022), eq 2, is the evidence. The paper takes the cage density from the structure. The workflow fits one shared density and uses three molecules for each subsystem; both can be model inputs. |
| `Osmotic_BSY` | [Yakubov, Bering and Serpinskii (1977)](https://doi.org/10.1007/BF01152680), eqs 4, 5 and 14 | Osmotic isotherm, f = K[a/(a_m − a)]^g | Printed equations; IAST with Sips isotherms if a_m g is the same for the two gases | The additive rule for the osmotic coefficient (eq 5) uses pure constants only. A state where the equations have three solutions gives no result. |
| `Lee_lattice` | [Lee (1973)](https://doi.org/10.1002/cjce.5450510611), eqs 13, 14b, 16 to 18 and 20 to 26 | Dual-site Langmuir | Printed equations term by term | **Binary data.** One interchange constant. The equation has two roots or no root. The paper does not say which root it uses; the workflow takes the branch from the calibration data. No Henry limit. |

## Adsorbed solution with constants from binary data

| Workflow | Source and equations | Pure isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `RAST_Hildebrand` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1 to 8 | Dual-site Langmuir | Table 10, all 11 points | **Binary data.** Two constants. The paper does not print the derivative of eq 5. Table 10 is reproduced only if the derivative acts on the spreading-pressure factor alone, and the loadings are then not exactly reciprocal. With eq 8 as printed the model is not ideal at low coverage. |
| `IAST_modified_Gamba` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1, 3, 4, 5, 9 and 11 | Langmuir, fitted to the upper half of the loading range | Table 9, modified column | **Binary data.** One constant at one total pressure in the paper. The workflow keeps the equivalent offset between the pure spreading pressures at other pressures and flags states outside the calibration pressures. No Henry limit. |

## Papers that give no new workflow

| Paper | Result of the reading |
| --- | --- |
| [Moon and Tien (1987)](https://doi.org/10.1021/ie00070a019) | The equations of `IAST_OM` with a different iteration. |
| [Rota et al. (1988)](https://doi.org/10.1021/ie00077a022) | One constant for each pair from binary data. With a constant of zero it is `Ruthven_generalized` with two molecules in a subsystem. |
| [Bussey (1966)](https://doi.org/10.1021/i160017a018) | Eq 22 is the equation of `BET_common` for gas mixtures. |
| [Payne et al. (1968)](https://doi.org/10.1021/i160027a004) | The pure equation of state is that of `EOS2D_Eyring`. The mixing rule needs constants of the gases that the pure isotherms do not give. |
| [Nitta and Yamaguchi (1992)](https://doi.org/10.1252/jcej.25.420), [Ustinov and Do (2002)](https://doi.org/10.1021/la011514u) | Structural inputs: amounts of sites or cavities and occupancies. |
| [Stoeckli et al. (2002)](https://doi.org/10.1260/026361702320360603) | IAST with a Dubinin pure isotherm. It needs saturation pressures. |
| [Staudt et al. (1998)](https://doi.org/10.1023/a:1008887320311) | Four cross constants from binary total loadings. |
| [Myers (2003)](https://doi.org/10.1023/a:1023807128914) | The mixture rule is IAST. The Langmuir isotherm with a virial factor is not in the package. |
| [Bering and Serpinskii (1972)](https://doi.org/10.1007/bf00855678) | A graphical calculation that needs affinity coefficients and limiting fillings. |
| [Broughton (1948)](https://doi.org/10.1021/ie50464a036) | A statement on the consistency of the binary Langmuir equation and a test. No isotherm. |
