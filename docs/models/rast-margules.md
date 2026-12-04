# RAST with Margules activity coefficients

This note covers five workflows. All five use the same dual-site Langmuir (DSL) pure-component inputs and differ only in the activity coefficient model of the adsorbed phase.

| No. and ID | Composition term | Spreading-pressure term | Parameters fitted to binary loadings at one temperature |
|---|---|---|---|
| 55 `RAST_DSL_ABC` | Symmetric, one-parameter Margules | Fitted damping | Interaction strength and damping coefficient |
| 62 `RAST_DSL_Margules3` | Asymmetric, three-suffix Margules | Fitted damping | Two directional interactions and damping coefficient |
| 68 `RAST_DSL_Margules1_const` | Symmetric, two-suffix Margules | None | One interaction |
| 69 `RAST_DSL_Margules3_const` | Asymmetric, three-suffix Margules | None | Two directional interactions |
| 70 `RAST_DSL_Margules3_capacity` | Asymmetric, three-suffix Margules | Damping fixed from both pure saturation capacities | Two directional interactions |

The *two-suffix* equation has one composition parameter. The *three-suffix* equation has two. At fixed temperature the symmetric damped equation is the Siperstein–Myers ABC form of workflow 55. Luberti et al. call it RAST–1-Margules. Workflow 70 uses the equation of 62 with a different parameter constraint. The [catalogue](../workflows.md) counts these aliases and fitting choices accordingly. [Siperstein & Myers](https://doi.org/10.1002/aic.690470520) · [Luberti et al., §2.3](https://doi.org/10.1007/s10450-021-00324-w)

## Equations

Let $x_i$ be the adsorbed mole fractions, $\psi$ the reduced spreading pressure in mol/kg and $G=g^E/(RT)$ the dimensionless molar excess Gibbs energy. The symmetric composition term is $H=a x_1 x_2$. The asymmetric term is $H=x_1x_2(a_{12}x_2+a_{21}x_1)$, with $a_{12}=\ln\gamma_1^\infty$ in the composition-only equation. Equal directional coefficients give the symmetric form.

For 68 and 69, $G=H$. For 55, 62 and 70, $G=H[1-\exp(-C\psi)]$, where $C$ has units kg/mol. In 70 the capacity of each pure gas is the sum of its two DSL site capacities, and $C=(1/Q_1+1/Q_2)/2$ stays constant during the calculation. Krishna and van Baten tested this choice for toluene/1-propanol in DAY-13. The choice assumes that the data give an estimate of the pure saturation capacities. [2024 study and SI, pp. S48–S50](https://doi.org/10.1016/j.memsci.2024.122635)

All five use the same pure reference state at the mixture spreading pressure. The reciprocal total loading is $\sum_i x_i/q_i^0 + (\partial G/\partial\psi)_{T,x}$. The derivative is zero for 68 and 69. For 55, 62 and 70 it contributes $C H\exp(-C\psi)$. At fixed mixed composition, the damped forms recover ideal mixing as the loading goes to zero. The constant forms can keep activity coefficients different from one there. Pure-component endpoints alone cannot show this difference. [Luberti et al., Eqs. 14–23](https://doi.org/10.1007/s10450-021-00324-w)

## Inputs

- Two pure-component isotherms. The package fits DSL to each.
- Component-resolved binary data at the fitted temperature. The fit minimizes the error in the component loadings.

In the workbench, open **Data → List → Adsorbed solution theories**. The entries become available when you load binary calibration data. In the CLI, select a workflow by number or by its stable ID.

## Checks against the source

The cited papers give the activity equations and, for workflow 70, the capacity rule. The workflows use the DSL pure-component fits and the component-loading objective of the package. To reproduce a published isotherm you also need the pure-component models, parameters, fitting data and objective of the authors.

- Tondeur, Bonnot and Luo considered CO₂/CH₄ adsorption on activated carbon with gravimetric data. Jung et al. give the two composition-only activity equations explicitly for binary hydrocarbon adsorption. Their pure-component fits were Langmuir. [Tondeur et al. (2004)](https://doi.org/10.1023/B:ADSO.0000039871.54178.1b) · [Jung et al. (2020), Eqs. 6–7 and Table 2](https://doi.org/10.1016/j.egyr.2019.09.017)
- Kaur and Marshall used one constant interaction energy in their symmetric composition-only model of humid CALF-20. Its dimensionless parameter at fixed temperature is $a=A/(RT)$. Their pure-component isotherms were modified Sips. The source is a preprint. [Kaur & Marshall, Eqs. 7–10](https://doi.org/10.26434/chemrxiv-2023-2cp2c)
- Krishna and van Baten compared asymmetric Margules models for water/alcohol adsorption. The 2024 SI also compares damping choices. Le et al. used simulation data for ethanol/water in 185 siliceous zeolites to test the fit and the dependence on adsorption potential. [2020 study](https://doi.org/10.1021/acsomega.0c04491) · [2024 SI](https://pure.uva.nl/ws/files/187424693/1-s2.0-S0376738824002291-mmc1.pdf) · [Le et al. (2025)](https://doi.org/10.1063/5.0230109)

## Limits

- A comparison of accuracy needs a common set of calibration and evaluation conditions.
- At one temperature, an ABC fit identifies only the combination A + BT. [ABC](https://doi.org/10.1002/aic.690470520)
