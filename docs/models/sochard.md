# RAST with ordinary NRTL or UNIQUAC

Sochard, Fernandes and Reneaume measured the partial pressures and component loadings of methyl ethyl ketone and isopropanol on activated carbon at 303.15 K. They fitted pure Tóth isotherms and compared two activity models of the adsorbed solution. Both use activity coefficients that depend on adsorbed composition at fixed temperature. Their contribution to the inverse total loading through the spreading-pressure derivative is zero. Nonunit activity coefficients can persist in a dilute binary gas, so predictions near zero pressure need a separate check. [Original article, Eqs. 2, 4–23 and Tables 2, 4 and 5](https://doi.org/10.1002/aic.12220)

| Workflow | Independent inputs | Binary fit |
|---|---|---|
| `RAST_T_Sochard_NRTL` | Two pure isotherms at the same temperature | Two directional energy differences divided by RT and one symmetric nonrandomness parameter α |
| `RAST_T_Sochard_UNIQUAC` | Two pure isotherms and the dimensionless molecular volume and surface parameters of both adsorbates in component order | Two positive directional Boltzmann factors |

Supply measured loadings for both gases at separate calibration conditions. MixIsoBench minimizes the squared relative errors of the two component loadings as in Eq. 23. Each observed calibration loading must be positive. Pure fits use the package Tóth regression with 0.1 ≤ t ≤ 5. The authors used relative residuals for the pure fit as well (Eq. 22). UNIQUAC requires `--uniquac-volume R1 R2` and `--uniquac-surface Q1 Q2`. The coordination number is 10 and the pure-species Boltzmann factors are 1.

NRTL calibration searches both dimensionless energy differences between −150 and 150 and α between 0 and 1 from multiple initial guesses. It includes the α = 0 limit, where only the sum of the two energy differences is identifiable. UNIQUAC fits log interaction factors between −15 and 15. These bounds are numerical choices in MixIsoBench. Inspect `predict.fitted_model` in Python to identify an optimum at a bound before interpreting its interaction parameters. Use withheld binary observations to evaluate prediction accuracy.

## Numerical checks

The two activity equations reproduce the independently tabulated ethanol–water activity coefficients. A separate forward construction at known adsorbed composition and spreading pressure checks conversion from each pair of activity coefficients to binary loadings. The tests also check pure limits and the derivative of loading with respect to log fugacity. [NRTL check](https://thermo.readthedocs.io/thermo.nrtl.html#thermo.nrtl.NRTL_gammas), [UNIQUAC check](https://thermo.readthedocs.io/thermo.uniquac.html#thermo.uniquac.UNIQUAC_gammas)

For the 25 adsorption states in Table 4, using the printed pure parameters of Table 2 gives an IAST relative RMS loading error of 0.772 by both the package solver and an independent numerical integration. Table 5 reports 0.75. The cause of this difference remains undetermined. A fresh NRTL fit gives 0.229, compared with the reported 0.20, with one directional parameter at the imposed upper bound of 150. These are in-sample fits. The article does not tabulate the fitted interactions or both molecular volume and area parameters for UNIQUAC, so the paper's UNIQUAC score of 0.37 has not been reproduced. The NRTL regression is also tested by recovering withheld loadings from an independent synthetic binary equation.
