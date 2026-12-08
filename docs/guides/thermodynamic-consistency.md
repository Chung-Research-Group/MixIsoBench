# Thermodynamic consistency of mixture models

This guide gives the background, the three conditions, the tests in MixIsoBench and the results of the tests on three CO2/N2 data sets.

A binary mixture model gives two loadings, $q_1(f_1, f_2)$ and $q_2(f_1, f_2)$, from the fugacities of the two gases. Measured mixture loadings are rare. Thus screening in MixIsoBench uses conditions that thermodynamics sets for every equilibrium model. These conditions do not need mixture data. They need only the model.

## Contents

1. [Background: the spreading pressure](#1-background-the-spreading-pressure)
2. [Condition 1: the pure-component limits](#2-condition-1-the-pure-component-limits)
3. [Condition 2: a symmetric Jacobian matrix](#3-condition-2-a-symmetric-jacobian-matrix)
4. [Condition 3: a stable adsorbed phase](#4-condition-3-a-stable-adsorbed-phase)
5. [The tests in MixIsoBench](#5-the-tests-in-mixisobench)
6. [Results on three data sets](#6-results-on-three-data-sets)
7. [Consistency and accuracy](#7-consistency-and-accuracy)
8. [Limits of the tests](#8-limits-of-the-tests)

## 1. Background: the spreading pressure

The adsorbed molecules form a phase on the surface of the adsorbent. In this phase, the spreading pressure $\pi$ has the function that the pressure has in a gas. It is a force per length of surface, and it increases when more molecules adsorb.

For one gas at constant temperature, the Gibbs adsorption equation relates the spreading pressure to the loading $q$ (mol/kg) and the fugacity $f$:

$$\frac{A\,d\pi}{RT} = q \; d\ln f$$

$A$ is the surface area per mass of adsorbent. MixIsoBench uses the reduced spreading pressure $\psi = A\pi/RT$, in mol/kg. Integrate the equation from zero fugacity:

$$\psi(f) = \int_0^{f} \frac{q(f')}{f'}\, df'$$

IAST uses this integral: the two gases in the mixture have pure reference states with the same $\psi$ (Myers and Prausnitz, 1965).

For a binary mixture at constant temperature, the Gibbs adsorption equation has one term for each gas:

$$d\psi = q_1 \, d\ln f_1 + q_2 \, d\ln f_2$$

This equation is the key to the three conditions. It says that $\psi$ is a function of state of the adsorbed phase, and that each loading is a derivative of this function:

$$q_1 = \frac{\partial \psi}{\partial \ln f_1}, \qquad q_2 = \frac{\partial \psi}{\partial \ln f_2}$$

A mixture model that comes from one function $\psi(\ln f_1, \ln f_2)$, for example from a grand partition function, obeys condition 2 below. One that comes from an exact grand partition function also obeys condition 3; an approximate one, such as a mean-field lattice model, can violate it. A model that gives $q_1$ and $q_2$ as two separate equations does not always obey conditions 2 and 3.

## 2. Condition 1: the pure-component limits

If gas 2 is absent ($f_2 = 0$), then $q_2 = 0$ and $q_1$ is the pure-component isotherm of gas 1. The same applies for gas 1 absent.

This condition looks trivial, but some published equations do not obey it. For example, eq 5 of Chilev, Langlois and Lamari (2022) gives a nonzero loading for a gas that is absent (see the [mixture model audit](../literature/mixture-model-audit.md)).

## 3. Condition 2: a symmetric Jacobian matrix

The Jacobian matrix tells how the loadings change when the fugacities change:

$$J_{ij} = \frac{\partial q_i}{\partial \ln f_j}$$

$J_{11}$ is the change of $q_1$ when $f_1$ increases. $J_{12}$ is the change of $q_1$ when $f_2$ increases. In competitive adsorption, $J_{12}$ and $J_{21}$ are usually negative: more of one gas pushes the other gas off the surface.

Each loading is a first derivative of $\psi$. Thus, each element of $J$ is a second derivative of $\psi$. The order of two derivatives does not change the result:

$$J_{12} = \frac{\partial^2 \psi}{\partial \ln f_2 \, \partial \ln f_1} = \frac{\partial^2 \psi}{\partial \ln f_1 \, \partial \ln f_2} = J_{21}$$

This is a Maxwell relation of the adsorbed phase. In words: when the fugacity of gas 2 increases by a small fraction, the loading of gas 1 changes by the same amount as the loading of gas 2 changes when the fugacity of gas 1 increases by the same fraction.

### Example: the extended Langmuir model

The extended Langmuir model gives

$$q_i = \frac{q_{s,i}\, b_i f_i}{1 + b_1 f_1 + b_2 f_2}$$

With $D = 1 + b_1 f_1 + b_2 f_2$, the two cross derivatives are

$$J_{12} = -\frac{q_{s,1}\, b_1 f_1 \, b_2 f_2}{D^2}, \qquad J_{21} = -\frac{q_{s,2}\, b_1 f_1 \, b_2 f_2}{D^2}$$

Thus $J_{12}/J_{21} = q_{s,1}/q_{s,2}$. The matrix is symmetric only if the two gases have the same saturation capacity. A fit of each pure-component isotherm alone (`EL_free`) gives two different capacities, and the model then does not obey the Gibbs adsorption equation. A joint fit with one capacity (`EL_common`) obeys it.

The extended Sips form, $q_i = q_{s,i} u_i/(1 + u_1 + u_2)$ with $u_i = (b_i f_i)^{n_i}$, gives $J_{12}/J_{21} = (q_{s,1}/n_1)/(q_{s,2}/n_2)$. It obeys the equation if $q_{s,1}/n_1 = q_{s,2}/n_2$ (`LRC_consistent`, and the fit `consistent` of the [composer](composer.md)).

### What goes wrong when the matrix is not symmetric

If $J_{12} \ne J_{21}$, no function $\psi$ gives the two loadings. Then the spreading pressure of a mixture depends on the path to the state. Integrate $d\psi = q_1\,d\ln f_1 + q_2\,d\ln f_2$ to the state $f_1 = f_2 = 1$ bar for an extended Langmuir model with $b_1 = b_2 = 1$ bar⁻¹, $q_{s,1} = 2$ mol/kg and $q_{s,2} = 1$ mol/kg:

| Path | First step | Second step | ψ (mol/kg) |
| --- | --- | --- | --- |
| A | Increase $f_1$ from 0 to 1 bar with $f_2 = 0$: $2\ln 2 = 1.386$ | Increase $f_2$ from 0 to 1 bar with $f_1 = 1$ bar: $\ln(3/2) = 0.405$ | 1.792 |
| B | Increase $f_2$ from 0 to 1 bar with $f_1 = 0$: $\ln 2 = 0.693$ | Increase $f_1$ from 0 to 1 bar with $f_2 = 1$ bar: $2\ln(3/2) = 0.811$ | 1.504 |

The two paths give two different values. With equal capacities, both paths give $q_s \ln 3$. Thus, a calculation that needs the spreading pressure or the free energy of the adsorbed mixture has no unique result.

## 4. Condition 3: a stable adsorbed phase

The second derivatives of $\psi$ also describe the stability of the adsorbed phase. In a stable phase, $\psi$ is a convex function of $\ln f_1$ and $\ln f_2$. Its matrix of second derivatives, which is $J$, then has no negative eigenvalue.

Two consequences are easy to see:

- $J_{11} \ge 0$ and $J_{22} \ge 0$. When the fugacity of a gas increases, the loading of that gas does not decrease.
- $J_{11} J_{22} \ge J_{12} J_{21}$. The competition between the two gases is not stronger than the response of each loading to the fugacity of its own gas.

For a symmetric $J$, a negative eigenvalue at a point ($f_1$, $f_2$) means that the model describes an adsorbed phase that can split into two phases, and the model then gives a loading that is not the equilibrium loading. A model with a nonsymmetric $J$ has no function $\psi$. For it, the test on $(J + J^\mathsf{T})/2$ checks only that $\sum_i \Delta q_i \, \Delta \ln f_i$ is not negative for any small change of the two fugacities, which every stable phase obeys. A strongly nonsymmetric $J$ can fail this test although $J_{11}$, $J_{22}$ and the determinant of $J$ are positive. On the CALF-20 data of section 6, five workflows had a negative eigenvalue at a tested grid point: `DBET_free_aligned`, `DBET_free_crossed`, `ICA_DA`, `Jovanovic_mixture` and `PT_DA`. At every failing grid point of these five, $J_{11}$, $J_{22}$ and the determinant of $J$ were positive, so the exclusions come from the asymmetry of $J$, not from a predicted phase separation.

## 5. The tests in MixIsoBench

| Condition | Test | Where | Default |
| --- | --- | --- | --- |
| 1. Pure-component limits | The tests of the individual models check that the model gives zero loading for an absent gas and the pure-component isotherm of the other gas. Screening gives the NRMSE of the pure-component fit: it evaluates the workflow at $y_1 = 0$ and $y_1 = 1$ and compares it with the pure-component data. | Test suite; Screening view, columns **Pure-component fit NRMSE** | The NRMSE limit is off |
| 2. Symmetric Jacobian matrix (symmetry test) | $D = \|J_{12} - J_{21}\| / \max_{ij}\|J_{ij}\|$ at each tested grid point. A workflow fails at a grid point if $D > 10^{-3}$. | Screening view, column **Not symmetric** and switch in **Limits**; `Session.report(gibbs_check=True)` | Reported. Excludes only when the symmetry test is on |
| 3. Stable adsorbed phase (stability test) | The smallest eigenvalue of $(J + J^\mathsf{T})/2$ at each tested grid point. A workflow fails at a grid point if the eigenvalue is less than $-10^{-4} \max_{ij}\|J_{ij}\|$. | Screening view, reason "negative eigenvalue" | Excludes |

Screening calculates $J$ by central differences. It changes $\ln f_1$ and $\ln f_2$ by $\pm 0.001$ at every second grid point. The symmetric workflows of the CALF-20 example give $D < 10^{-7}$ with this step. The workflows that fail give $D > 10^{-2}$. Thus the limit $10^{-3}$ is far from both groups.

The stability test uses only the symmetric part of $J$. Thus a workflow with a nonsymmetric $J$ can pass it, and a strongly nonsymmetric $J$ can fail it. For this reason, the symmetry test is a separate test.

**Stability test and symmetry test.** The stability test applies condition 3. It also excludes a workflow whose calculation fails at a grid point, and a workflow that gives no value at any grid point. A workflow that uses the pure-component tables directly gives no value where it needs the tables outside their range. Screening always uses the stability test. The symmetry test applies condition 2 and is optional. In the workbench, switch on **Exclude if the Jacobian matrix is not symmetric** in **Limits** on the Screening view. In Python:

```python
report = session.report()                      # stability test
checked = session.report(gibbs_check=True)     # stability and symmetry tests
for row in report["table"]:
    print(row["workflow"], row["n_asymmetric"], row["n_checked"], row["max_asymmetry"])
```

## 6. Results on three data sets

Screening with and without the symmetry test was applied to three CO2/N2 data sets: structured CALF-20 at 25 °C (Nguyen et al., 2022), and ZSM-5 at 25 °C and 45 °C (Hefti et al., 2015). The runs used these conditions:

- **CALF-20 data.** The files of the [CALF-20 example](../../examples/calf20_co2_n2/README.md): the pure-component isotherms at 298.15 K and the seven binary data points of `validation.csv`. The binary data points were measured at about 22 °C at 0.97 bar. The example compares them with the 25 °C pure-component isotherms.
- **ZSM-5 data.** The pure-component isotherms and the binary data points of the supplementary tables of Hefti et al. (2015) at 298.15 K (10 binary data points) and 318.15 K (13 binary data points). The tables give excess loadings. They were changed to absolute loadings with eqs 4, 11 and 12 of the paper, adsorbed-phase densities of 21.76 mol/L (CO2) and 28.8 mol/L (N2), and the ideal-gas density of the bulk gas. The repository does not contain these files.
- **Workflows.** The 89 workflows of the library in the default selection: the 114 workflows except the 24 that fit binary calibration data and `gBET_VLE`, which needs dew-point data. Seven of the 89 need an input that these data sets do not give: a shared site capacity (`CAMT_AM`, `CAMT_GM`), area ratios (`Chen_gL_predictive`) or model inputs (`MSAM_Jensen`, `Nitta_heterogeneous`, `Ruthven_cage`, `Ustinov_cavity`). They give no result. The workbench does not select these seven, so its default selection has 82 workflows. The counts below are the same for both selections.
- **Grid.** One temperature in each run. 17 total pressures, log-spaced from half the lowest to the highest pressure of the binary data points: 0.485 to 0.97 bar (CALF-20), 0.6 to 10 bar (ZSM-5, 25 °C) and 0.6025 to 10.1 bar (ZSM-5, 45 °C). 15 compositions y1 from 0.05 to 0.95. As in the workbench, the grid also contains the pressures of the binary data points if there are six or fewer, and their compositions if there are eight or fewer. Thus the CALF-20 grid also contains the seven compositions of the binary data points, and the ZSM-5 grids contain only the 17 × 15 nodes. In the workbench, select the temperature, set **P min** and **P max** in **Grid** to these values and keep the other defaults.

The errors are mean absolute logarithmic errors of the two loadings at the measured binary data points: the mean over the data points of (|ln(q1/q1,meas)| + |ln(q2/q2,meas)|)/2. The most accurate model is the model of the retained workflow with the smallest error.

| | CALF-20, 25 °C | ZSM-5, 25 °C | ZSM-5, 45 °C |
| --- | --- | --- | --- |
| Retained workflows, stability test / with symmetry test | 76 / 59 | 71 / 55 | 71 / 54 |
| Workflows that the stability test retains and the symmetry test removes | 17 | 16 | 17 |
| Models, stability test / with symmetry test | 34 / 26 | 33 / 26 | 33 / 25 |
| Selectivity band $S_{84}/S_{16}$ at the binary data points, median | 9.95 / 8.13 | 1.55 / 1.35 | 1.56 / 1.26 |
| Measured selectivities inside the band | 7 of 7 / 7 of 7 | 7 of 10 / 6 of 10 | 10 of 13 / 8 of 13 |
| Error of the consensus | 0.314 / 0.268 | 0.089 / 0.099 | 0.063 / 0.064 |
| Most accurate model | SIAST (`SIAST_DSL_aligned` and `SIAST_DSL_crossed`, equal errors) / the same | Two-dimensional SRK equation of state (`EOS2D_SRK`) / the same | `EOS2D_SRK` / the same |

Which workflows fail the symmetry test depends on the model and also on the fitted parameters. The lists include the workflows that the stability test removes.

- **Fail on all three data sets (20 workflows):** `AHEL_uniform`, `BET_free`, `DBET_free_aligned`, `DBET_free_crossed`, `DSL_free_aligned`, `DSL_free_crossed`, `DSL_sequential_PP`, `EL_free`, `Huttig_layerwise`, `Huttig_mixture`, `ICA_DA`, `Jovanovic_mixture`, `Jovanovic_multilayer`, `KidnayMyers`, `LRC_free`, `PT_DA`, `SipsHenry_dry`, `Toth_common_exponent_free_q`, `VSM_aNRTL`, `dsEL_geometric`.
- **Fail on some data sets (3 workflows):** `DSL_sequential_PN` fails on ZSM-5 at the two temperatures but not on CALF-20. On CALF-20 the weaker CO2 site has a very large capacity, so the N2 capacity on that site is almost equal to the CO2 capacity. `HEL_matched_U` fails on CALF-20 and on ZSM-5 at 25 °C. On ZSM-5 at 45 °C its UNILAN pure-component fit did not converge, so it has no Jacobian matrix there. `Wilkins_selected` fails on CALF-20. On ZSM-5 it gives no value, because the site pairing needs a choice or binary calibration.
- **Pass on all three (54 workflows):** the IAST workflows except `IAST_U`, the vacancy solution workflows (`VST_*`), `EOS2D_Eyring`, `EOS2D_PR`, `EOS2D_SRK`, `EL_common`, `LRC_consistent`, `Toth_consistent`, the workflows with shared site capacities (`DSL_common_*`, `DBET_common_*`, `BET_common`), `DSL_sequential_EES`, `SIAST_*`, `SEI_*`, `HIAS_binomial`, `MREL`, `MR_MSL`, `multisite_Langmuir`, `Jaroniec_associates`, `Ruthven_generalized`, `Osmotic_BSY`, `Nitta_mobile`, `Nakahara_HdB`, `Franses_*`, `LV2`, `aNRTL_tL_predictive`, and `dsEL_P1`, `dsEL_P2` and `dsEL_arithmetic`.
- **No Jacobian matrix on one data set or more (12 workflows):** The seven workflows that need an input that was not given have no Jacobian matrix on any data set. `Cook_Basmadjian` uses the pure-component tables directly. It has no Jacobian matrix on any data set: on ZSM-5 at 25 °C it could not invert the pure-component isotherm, and on the other two data sets it gave no value at any grid point, so the stability test removes it. `EOS2D_ZGR` and `EOS2D_vdW` have no pure-component fit on ZSM-5 at 25 °C, and `EOS2D_ZGR` also has none at 45 °C. The UNILAN pure-component fit of `HIAS_U_matched` and `IAST_U` did not converge on ZSM-5 at 45 °C. Where these four workflows have a Jacobian matrix, they pass the symmetry test.

## 7. Consistency and accuracy

Consistency is a necessary property of a thermodynamic model. It is not a measure of accuracy:

- IAST obeys all three conditions by construction. It assumes an ideal adsorbed solution and can still be far from the measured loadings. On CALF-20, `IAST_DSL` gave N2 loadings that were too low by a factor of 1.3 to 2.6 at the seven binary data points (median 1.9).
- Some workflows that fail the symmetry test are close to the measured loadings. On ZSM-5 at 25 °C, `AHEL_uniform` fails the symmetry test, and only one retained workflow (`EOS2D_SRK`) had a smaller error.

On CALF-20 the symmetry test moved the consensus closer to the measured loadings. On ZSM-5 at 25 °C it moved the consensus away from the measured loadings, and at 45 °C it changed the error by less than 1%. At the two ZSM-5 temperatures, its narrower band contained fewer of the measured selectivities. Thus the workbench gives both results. Use the symmetry test when the model must be thermodynamically consistent, for example when a later calculation needs the spreading pressure or the free energy of the adsorbed phase. Compare the results with and without the symmetry test to see how much the inconsistent workflows change the consensus and its band.

## 8. Limits of the tests

- The tests use the grid points of the run. A workflow can fail between the grid points or outside the grid. Thus the counts of section 6 change with the grid. With the default pressure range of the workbench, which is the range of the pure-component isotherms, two counts on ZSM-5 change. At 25 °C (0.1 to 10 bar), `KidnayMyers` has no negative eigenvalue at the tested grid points, so the stability test retains 72 workflows. At 45 °C (0.246 to 9.9 bar), `Cook_Basmadjian` gives values at part of the grid, so the stability test retains 72 workflows. It fails the symmetry test at 16 tested grid points, so the symmetry test retains 54 workflows, as on the benchmark grid.
- The central differences have a numerical error. A model whose capacities are almost equal can pass the symmetry test although it is not exactly symmetric.
- The tests are for binary mixtures at one temperature. They do not test the temperature dependence, for example the consistency of the isosteric heats of the two gases.
- A workflow that fails at the tested grid points gets no Jacobian matrix there. Screening then excludes it as a failure, not as an asymmetry.
- A workflow that gives no value at the tested grid points also gets no Jacobian matrix, but screening does not exclude it. An example is `Cook_Basmadjian` on CALF-20: it uses the pure-component tables directly and gives no value outside their range.

## References

- A. L. Myers and J. M. Prausnitz, Thermodynamics of mixed-gas adsorption, *AIChE J.* **11**, 121–127 (1965). https://doi.org/10.1002/aic.690110125
- T. T. T. Nguyen, J.-B. Lin, G. K. H. Shimizu and A. Rajendran, Separation of CO2 and N2 on a hydrophobic metal organic framework CALF-20, *Chem. Eng. J.* **442**, 136263 (2022). https://doi.org/10.1016/j.cej.2022.136263
- M. Hefti, D. Marx, L. Joss and M. Mazzotti, Adsorption equilibrium of binary mixtures of carbon dioxide and nitrogen on zeolites ZSM-5 and 13X, *Microporous Mesoporous Mater.* **215**, 215–228 (2015). https://doi.org/10.1016/j.micromeso.2015.05.044

Further reading on consistency conditions for binary adsorption models: M. B. Rao and S. Sircar, Thermodynamic consistency for binary gas adsorption equilibria, *Langmuir* **15**, 7258–7267 (1999). https://doi.org/10.1021/la981341h
