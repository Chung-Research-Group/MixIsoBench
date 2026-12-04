# Workflows from the second literature search

This note covers the 21 workflows that came from the [second search of the literature](../literature/century.md#second-search-1-december-2026), and the twelve workflows from the papers and the thesis that were read later from the PDFs ([last section](#workflows-from-the-papers-read-later)). Of the 21, seventeen use pure-component isotherms only. Four also use binary data; their rows are marked **Binary data**. Each row gives the source and its equations, the pure-component isotherm, the check of the code against the source, and the conventions or limits that the source does not fix. The docstring of each module gives the equations.

Fugacity is in bar and loading in mol/kg in all workflows. A workflow that has no solution at a data point gives no result for that data point.

## Ideal adsorbed solution with other pure-component isotherms or solutions

These workflows use the mixture rule of Myers and Prausnitz. They have the same model as the other IAST workflows.

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `IAST_OM` | [O'Brien and Myers (1985)](https://doi.org/10.1021/i200031a049), eqs 3 to 33; [1988](https://doi.org/10.1021/ie00083a021), eqs 28 to 38 | O'Brien–Myers: Langmuir with a second term for the variance of the energy | Table II of the 1985 paper and Table III of [Moon and Tien](https://doi.org/10.1021/ie00070a019) | The fit keeps the variance at or below 4, where the isotherm increases with pressure. The iteration fails for a capacity ratio above about 40. |
| `IAST_F` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1 to 5 and 14 | Freundlich | Printed equations; equal to the numerical IAST solution | No Henry limit. The exponent is between 0.01 and 1. |
| `IAST_VSM` | [Kaul (1984)](https://doi.org/10.1021/i200027a014), eq 4 and eqs 5 to 8 | Vacancy solution isotherm with Wilson coefficients | Printed equations term by term | The pure-component fit is that of `VST_Wilson_original`. |
| `IAST_explicit_FR` | [Frey and Rodrigues (1994)](https://doi.org/10.1002/aic.690400121), eqs 6 to 9 | Eq 9 of the paper, three constants | Equal to the numerical IAST solution for the same pure-component isotherms | The pure-component isotherm does not saturate. A data point above the limit pressure of eq 7 has no solution. |
| `IAST_explicit_TM` | [Tarafder and Mazzotti (2012)](https://doi.org/10.1002/ceat.201100274), eqs 22 to 25 | Quadratic for one gas, Langmuir for the other, one saturation constant | Equal to the numerical IAST solution for the same pure-component isotherms | The capacity ratio is two. The fit tries the two assignments of the gases and keeps the better one. The paper is written for liquid concentrations. |
| `Franses_MLIAS` | [Franses et al. (1995)](https://doi.org/10.1021/la00008a050), eqs 40 to 47 | Scaled-particle isotherm of hard discs, eq 40 | Printed equations term by term | The paper treats two solutes at a fluid interface. |

The Padé approximation of Frey and Rodrigues for Langmuir isotherms (eq 18) is in `src/mixture_isotherms/adsorbed_solution/frey_rodrigues.py`. It reproduces the column "1/2 Padé" of Table 1 of the paper. It is not a workflow, because `IAST_L` gives the exact solution and the approximation has no solution at some data points.

## Mobile adsorbed phase

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `Franses_SPT` | [Franses et al. (1995)](https://doi.org/10.1021/la00008a050), eqs 12 to 17 | Scaled-particle isotherm of hard discs | Printed equations; the conditions of Figure 6; reciprocal loadings | The ratio of the disc areas is the inverse ratio of the fitted capacities (eq 17). No attraction. |
| `Nitta_mobile` | [Nitta et al. (1991)](https://doi.org/10.1252/jcej.24.312), eqs 10, 19, 29, 31 and 36, Table 1 | Hard discs with van der Waals attraction on four energy patches | Printed equations; the parameters of Table 2 against the binary data of Table 3; reciprocal loadings | The paper takes the attraction from the Lennard-Jones depth and fits two energy parameters at three temperatures. The workflow fits the attraction at one temperature, and the cross constant k12 is zero. |

## Equal loading

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `KidnayMyers` | [Kidnay and Myers (1966)](https://doi.org/10.1002/aic.690120525), eqs 3 to 9 | Dual-site Langmuir | Printed equations; equal to IAST for isotherms shifted along log pressure | The paper uses graphs of the pure-component isotherms. For other isotherms the loadings are not reciprocal. |
| `Masukawa` | [Masukawa and Kobayashi (1968)](https://doi.org/10.1002/aic.690140512), eqs 7, 12a, 13a and 14 | Toth, exponent at most one | Eqs 5 and 6 and eqs 21 and 22 of the paper, with energies that depend on coverage | **Binary data.** One size ratio. The paper takes the function Ξ from a plot of mixture data. The workflow calculates Ξ from the pure-component isotherms: N\* Ξ′(N\*) = [ψ₁(N\*) − ψ₂(αN\*)]/N\* − (1 − α). This relation follows from eqs 5a, 6a and 7 and is not printed in the paper. A data point near the saturation of one gas can have no solution. |

## Sites, layers and cages

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `Jovanovic_mixture` | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002), eq 10 | Jovanović, q = q_m[1 − exp(−a f)] | Printed eqs 9 and 10; IAST of the two pure-component isotherms for one capacity | Independent capacities. The paper has no numerical example. |
| `Jovanovic_multilayer` | [Jabłoński (1984)](https://doi.org/10.1007/BF00810002), eq 14 | Jovanović with the factor exp(b f) | Printed eq 14 | With one capacity the loadings are reciprocal only if a₁b₂ = a₂b₁. |
| `Huttig_mixture` | [Jabłoński and Paderewski (1981)](https://doi.org/10.1007/BF00901833), eq 13 | Hüttig, q = q_m a f (1 + b f)/(1 + a f) | Printed eqs 7 to 13 | The paper states that eq 13 is the Gonzalez–Holland equation for an infinite number of layers. With b = 0 the workflow is `EL_free`. |
| `Huttig_layerwise` | [Jabłoński and Paderewski (1981)](https://doi.org/10.1007/BF00901833), eq 11 | Hüttig | Printed eqs 7 to 11 | The same total loading as `Huttig_mixture`, divided differently between the gases. |
| `Jaroniec_associates` | [Jaroniec (1978)](https://doi.org/10.1007/BF01638300), eqs 3 and 12 to 21, closure eq 28 | Single and double associates, eq 21 | Total coverage of eq 29 | The paper prints the total coverage. The workflow takes each loading from the derivative of the partition function. The two gases have one monolayer capacity. |
| `HEL_matched_U` | [Marczewski et al. (1989)](https://doi.org/10.1007/BF00809278), eqs 5 to 12 | UNILAN | Printed integral of eq 11; the Langmuir mixture for zero widths | The paper leaves the energy distribution open. The workflow uses the uniform distribution of the UNILAN isotherm. |
| `Ruthven_generalized` | [Ruthven and Wong (1985)](https://doi.org/10.1021/i100017a005), eqs 1 and 3 to 7 | Generalized statistical isotherm, eq 5 | Crossing point of Figure 4 of the paper | The code corrects two misprints of eq 7; [Rota et al. (1988)](https://doi.org/10.1021/ie00077a022), eq 2, is the evidence. The paper takes the cage density from the structure. The workflow fits one shared density and uses three molecules for each subsystem; both can be model inputs. |
| `Osmotic_BSY` | [Yakubov, Bering and Serpinskii (1977)](https://doi.org/10.1007/BF01152680), eqs 4, 5 and 14 | Osmotic isotherm, f = K[a/(a_m − a)]^g | Printed equations; IAST with Sips isotherms if a_m g is the same for the two gases | The additive rule for the osmotic coefficient (eq 5) uses pure-component constants only. A data point where the equations have three solutions gives no result. |
| `Lee_lattice` | [Lee (1973)](https://doi.org/10.1002/cjce.5450510611), eqs 13, 14b, 16 to 18 and 20 to 26 | Dual-site Langmuir | Printed equations term by term | **Binary data.** One interchange constant. The equation has two roots or no root. The paper does not say which root it uses; the workflow takes the branch from the calibration data. No Henry limit. |

## Adsorbed solution with constants from binary data

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `RAST_Hildebrand` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1 to 8 | Dual-site Langmuir | Table 10, all 11 points | **Binary data.** Two constants. The paper does not print the derivative of eq 5. Table 10 is reproduced only if the derivative acts on the spreading-pressure factor alone, and the loadings are then not exactly reciprocal. With eq 8 as printed the model is not ideal at low coverage. |
| `IAST_modified_Gamba` | [Gamba et al. (1989)](https://doi.org/10.1002/aic.690350609), eqs 1, 3, 4, 5, 9 and 11 | Langmuir, fitted to the upper half of the loading range | Table 9, modified column | **Binary data.** One constant at one total pressure in the paper. The workflow keeps the equivalent offset between the pure-component spreading pressures at other pressures and flags data points outside the calibration pressures. No Henry limit. |

## Papers that give no new workflow

| Paper | Result of the reading |
| --- | --- |
| [Moon and Tien (1987)](https://doi.org/10.1021/ie00070a019) | The equations of `IAST_OM` with a different iteration. |
| [Rota et al. (1988)](https://doi.org/10.1021/ie00077a022) | One constant for each pair from binary data. With a constant of zero it is `Ruthven_generalized` with two molecules in a subsystem. |
| [Bussey (1966)](https://doi.org/10.1021/i160017a018) | Eq 22 is the equation of `BET_common` for gas mixtures. |
| [Payne et al. (1968)](https://doi.org/10.1021/i160027a004) | The pure-component equation of state is that of `EOS2D_Eyring`. The mixing rule needs constants of the gases that the pure-component isotherms do not give. |
| [Nitta and Yamaguchi (1992)](https://doi.org/10.1252/jcej.25.420), [Ustinov and Do (2002)](https://doi.org/10.1021/la011514u) | Structural inputs: amounts of sites or cavities and occupancies. |
| [Stoeckli et al. (2002)](https://doi.org/10.1260/026361702320360603) | IAST with a Dubinin pure-component isotherm. It needs saturation pressures. |
| [Staudt et al. (1998)](https://doi.org/10.1023/a:1008887320311) | Four cross constants from binary total loadings. |
| [Myers (2003)](https://doi.org/10.1023/a:1023807128914) | The mixture rule is IAST. The Langmuir isotherm with a virial factor is not in the package. |
| [Bering and Serpinskii (1972)](https://doi.org/10.1007/bf00855678) | A graphical calculation that needs affinity coefficients and limiting fillings. |
| [Broughton (1948)](https://doi.org/10.1021/ie50464a036) | A statement on the consistency of the binary Langmuir equation and a test. No isotherm. |
| [Manz and Delgass (2026)](https://doi.org/10.1021/acsomega.5c13463) | A pure-component isotherm with one or more site groups. The paper does not apply it to gas mixtures and gives no mixture equation. |

## Workflows from the papers read later

These papers could not be opened during the search. They were read later from the PDFs, with the doctoral thesis of D. Wintgens (Université de Neuchâtel, 1999), which reprints [Stoeckli et al. (1997)](https://doi.org/10.1177/026361749701500904). Rows marked **Binary data** fit one or two constants to binary data.

| Workflow | Source and equations | Pure-component isotherm | Check | Convention or limit |
| --- | --- | --- | --- | --- |
| `IAST_explicit_IFS` | [Ilić et al. (2010)](https://doi.org/10.1016/j.chroma.2010.02.006), eqs 9 to 16, A1 to A10; [erratum (2011)](https://doi.org/10.1016/j.chroma.2011.06.076) | Quadratic, one common capacity | Equal to the numerical IAST solution to 1e-10, also for a trace gas; `IAST_explicit_TM` is the case b22 = 0 | The code removes the largest root of the cubic first; the printed root loses accuracy for a trace gas. The corrected Fig. 2 of the erratum does not agree with IAST of the isotherms of the text. |
| `HIAS_U_matched` | [Moon and Tien (1988)](https://doi.org/10.1016/0009-2509(88)80050-2) | UNILAN | Equal to `HEL_matched_U` when the two capacities are equal | IAST site by site, sites matched in the same energy order. The paper does not say how sites without a partner are treated; the code follows Fig. 11. |
| `HIAS_U_SM` | [Moon and Tien (1988)](https://doi.org/10.1016/0009-2509(88)80050-2) | UNILAN | As `HIAS_U_matched` | **Binary data.** The matching order (same or opposite) and the energy shift S. |
| `MSL_W_binary` | [Martinez and Basmadjian (1996)](https://doi.org/10.1016/S0009-2509(96)80004-2), eqs 6 to 8, 12 to 14 | Multisite Langmuir with Bragg–Williams interactions | Without interactions equal to `multisite_Langmuir` to 1e-11 | **Binary data.** The unlike energy W12. On CALF-20 the site numbers of both gases reach the bound of 20. |
| `Garbacz_bilayer` | [Garbacz et al. (1982)](https://doi.org/10.1016/0040-6090(82)90033-5), eqs 24, 28, 33 to 38 | Bilayer BET, one capacity | omega = 1 gives `Jaroniec_associates` (eq 40) | **Binary data.** The unlike stacking constant C_AB. Eq 39 as printed does not give eq 40; the code uses K_k/k = K_k/l. |
| `IAST_kmer_1D` | [Dávila et al. (2009)](https://doi.org/10.1016/j.cplett.2009.07.031), eqs 14 and 15 | Exact rod isotherm on a one-dimensional lattice | Printed eqs 14 and 15 to 1e-15; the printed θ* = 0.4998; equal to the numerical IAST solution to 1e-9 | With one site density the mixture is IAST of the two rod isotherms. The paper sets integer lengths; the fit takes lengths from 1 to 20, or model inputs. On CALF-20 the CO₂ length reaches 20. |
| `PT_DA` | [Rudziński et al. (1995)](https://doi.org/10.1016/0009-2509(95)00100-J), eq 111 with eqs 21 to 23 | Dubinin–Astakhov with a fitted limit pressure p' | Table 4 constants from Table 3 within 0.015; the curves of Fig. 5 | p' is a fitted constant, not the saturation pressure. Equal to IAST only for equal exponents and M₁E₁ = M₂E₂. The loadings are not reciprocal in general. The paper fits ln N; the code fits the loadings. |
| `JR_Gaussian_rho` | [Jaroniec and Rudziński (1975)](https://doi.org/10.1016/0039-6028(75)90093-X), eqs 9 and 11 | Langmuir with a Gaussian energy distribution, one capacity | Eq 11 by quadrature; the low-coverage forms of eqs 22 and 23 | **Binary data.** The correlation rho of the two energies. The paper prints the total; the component loadings use the same integral. rho = 1 is the matched-energy rule of `HEL_matched_U` with Gaussian distributions. |
| `IAST_DR` | Wintgens (1999), eqs 35, 38, 40 to 44: the Myers–Prausnitz–Dubinin (MPD) calculation | Dubinin–Radushkevich with a fitted saturation fugacity | All 18 rows of Table 6 of the thesis within 0.001 | The saturation fugacity is a fitted constant. For a gas far from saturation (N₂ at 298 K) the pure-component data do not fix it: on CALF-20 the N₂ fit error is the same for f_s from 1.2 to 10⁵ bar, and the mixture changes with it. |
| `IAST_DA` | Wintgens (1999), eq 46: the MPDA calculation | Dubinin–Astakhov, 1 ≤ n ≤ 7 | All 15 rows of Table 11 within 0.001 | As `IAST_DR`. On CALF-20 the CO₂ exponent reaches 7. |
| `ICA_DA` | Wintgens (1999), eqs 50 and 51; [Stoeckli et al. (1997)](https://doi.org/10.1177/026361749701500904) | Dubinin–Astakhov, 1 ≤ n ≤ 7 | Table 13 volumes within 0.0011 cm³/g | Vapours of immiscible liquids: each gas fills the pore volume that the other leaves free. Both pure-component limits fill one micropore volume. With Langmuir pure-component isotherms it is `EL_free`. Not thermodynamically consistent in general. The thesis variant in which the water constants change with the organic loading needs mixture data. |
| `Nakahara_HdB` | [Nakahara (1986)](https://doi.org/10.1016/0009-2509(86)87126-3), eqs 1 to 6, Fig. 4 | Hill–de Boer on Gaussian energy patches | The patch counts and pair counts of Fig. 4; Table 1 against Fig. 2 within 0.03 in log₁₀ q | The paper takes the two-dimensional van der Waals constants from the gas; the fit takes them from the pure-component isotherm and the covolume ratio from the capacities, as `Nitta_mobile` does. Eq 6 prints β_m = β₂x₁ + β₂x₂; the code uses the linear rule. |

| Paper | Result of the reading |
| --- | --- |
| [John et al. (1979)](https://doi.org/10.1016/0008-6223(79)90039-3) | Needs saturation pressures in the mixture standard state and liquid molar volumes. With fitted saturation pressures the loadings depend only on the total pressure. |
| [Tolmachev et al. (1984)](https://doi.org/10.1016/0008-6223(84)90020-4) | Needs saturation concentrations, molar volumes, the micropore volume and binary data of a reference mixture. Results only at complete pore filling. |
| [Ye et al. (2003)](https://doi.org/10.1016/S0008-6223(03)00328-2) | The organic loading at a relative humidity only; a constant from binary data or a correlation for BPL carbon. |
| [Kruk et al. (1995)](https://doi.org/10.1016/0039-6028(95)00681-8) | A lattice-gas study in reduced units, without real gases. |
| [Lee and O'Connell (1972)](https://doi.org/10.1016/0021-9797(72)90365-7) | Pure gases only; needs the surface area, the site density and molecular diameters. |
| [Dunne et al. (2003)](https://doi.org/10.1016/S0009-2614(03)01175-8) | The unlike-pair energies need mixture data; no combining rule. |
| [Webster and Drago (1999)](https://doi.org/10.1016/S1387-1811(99)00149-3) | The mixture rule gives only the total loading and does not say how the sites are shared. |
