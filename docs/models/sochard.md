# RAST with ordinary NRTL or UNIQUAC

This note covers two workflows: `RAST_T_Sochard_NRTL` and `RAST_T_Sochard_UNIQUAC`. Sochard, Fernandes and Reneaume measured the partial pressures and the component loadings of methyl ethyl ketone and isopropanol on activated carbon at 303.15 K. They fitted pure-component Tóth isotherms and compared two activity coefficient models of the adsorbed solution. [Original article, Eqs. 2, 4–23 and Tables 2, 4 and 5](https://doi.org/10.1002/aic.12220)

## Equations

The two activity coefficient models use activity coefficients that depend on the adsorbed composition at fixed temperature. Their contribution to the inverse total loading through the spreading-pressure derivative is zero. In UNIQUAC, the coordination number is 10 and the Boltzmann factors of the pure species are 1.

## Inputs

| Workflow | Independent inputs | Binary fit |
|---|---|---|
| `RAST_T_Sochard_NRTL` | Two pure-component isotherms at the same temperature | Two directional energy differences divided by RT and one symmetric nonrandomness parameter α |
| `RAST_T_Sochard_UNIQUAC` | Two pure-component isotherms and the dimensionless molecular volume and surface parameters of both adsorbates in component order | Two positive directional Boltzmann factors |

Supply the measured loadings of the two gases at separate calibration conditions. Each observed calibration loading must be positive. MixIsoBench minimizes the squared relative errors of the two component loadings, as in Eq. 23. The pure-component fits use the Tóth regression of the package with 0.1 ≤ t ≤ 5. The authors also used relative residuals for the pure-component fit (Eq. 22). UNIQUAC needs `--uniquac-volume R1 R2` and `--uniquac-surface Q1 Q2`.

The NRTL calibration searches the two dimensionless energy differences between −150 and 150 and α between 0 and 1, from multiple initial guesses. It includes the limit α = 0, where only the sum of the two energy differences is identifiable. The UNIQUAC calibration fits log interaction factors between −15 and 15. These bounds are numerical choices of MixIsoBench.

## Checks against the source

The two activity equations reproduce independently tabulated ethanol–water activity coefficients. A separate forward construction at known adsorbed composition and spreading pressure checks the conversion from each pair of activity coefficients to binary loadings. The tests also check the pure-component limits and the derivative of the loading with respect to log fugacity. [NRTL check](https://thermo.readthedocs.io/thermo.nrtl.html#thermo.nrtl.NRTL_gammas), [UNIQUAC check](https://thermo.readthedocs.io/thermo.uniquac.html#thermo.uniquac.UNIQUAC_gammas)

For the 25 binary data points of Table 4, the printed pure-component parameters of Table 2 give an IAST relative RMS loading error of 0.772. The package solver and an independent numerical integration give the same value. Table 5 gives 0.75. The cause of this difference is not known. A new NRTL fit gives 0.229; the paper gives 0.20. One directional parameter of this fit is at the imposed upper bound of 150. These are in-sample fits. The NRTL regression is also tested by the recovery of withheld loadings from an independent synthetic binary equation.

## Limits

- Activity coefficients different from one can remain in a dilute binary gas. Thus predictions near zero pressure need a separate check.
- Before you interpret the interaction parameters, look at `predict.fitted_model` in Python to find an optimum at a bound.
- Use withheld binary observations to evaluate the prediction accuracy.
- The article does not tabulate the fitted interactions or both the molecular volume and area parameters for UNIQUAC. Thus the relative root-mean-square loading error of 0.37 that the paper gives for UNIQUAC is not reproduced.
