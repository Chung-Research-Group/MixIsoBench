# Virial excess mixing coefficients

This note covers the workflow `VEMC_T`. It corrects the IAST component fugacities with three virial excess mixing coefficients that it fits to binary data. Qi and LeVan give the original binary expression. Eqs. 13–14 of Wang and LeVan write it explicitly. [Qi and LeVan (2005)](https://doi.org/10.1021/ie049110v), [Wang and LeVan (2010)](https://doi.org/10.1021/je100053g)

## Equations

`VEMC_T` corrects the IAST component fugacities at fixed adsorbed amounts $n_1,n_2$. The correction to $\ln f_1$ is $2b_{12}n_2+3c_{112}n_1n_2+\tfrac{3}{2}c_{122}n_2^2$. An exchange of the species labels gives the second equation. With loadings in mol/kg, the units of $b_{12}$ and of the two third virials are kg/mol and kg²/mol².

## Inputs

Supply two pure-component isotherms and separate binary calibration data at one temperature. The standard benchmark Toth fits keep $0.1 \le t \le 1$. The three coefficients minimize the unweighted sum of squared log-fugacity residuals of the two gases at the supplied binary loadings. This fit uses the two measured component loadings and fugacities.

Other calibrations exist. Wang and LeVan fitted only the CO₂ pressure in their water-preloading experiment. Mitchell and LeVan later calibrated the virial corrections on trace binary adsorption and kept the rest of the composition range for the test. [Mitchell and LeVan (2014)](https://doi.org/10.1021/ie500765r)

## Checks against the source

The tests cover an analytical competitive Langmuir case, the recovery of known coefficients, an independent Toth quadrature at published 13X conditions, the pure-component limits and the numerical derivatives of loading and spreading pressure.

One literature check is open. With the 43 transcribed 13X measurements and the printed coefficients of Wang and LeVan, the code gives normalized errors of 16.44 for IAST and 7.23 for VEMC. Table 4 gives 16.6 and 3.4. A new fit of the three coefficients to the same 43 CO₂ pressures gives a minimum of 3.63 with the published objective. The test suite records this literature comparison as a strict expected failure. Agreement with the published 13X aggregate is not confirmed.

## Limits

- The forward solver looks for locally stable solutions from three starts. If it finds multiple stable solutions, it selects the one with the highest calculated spreading pressure. It can miss other branches.
- The output reports an unresolved data point as a failed prediction.
- The pure-range flag compares each virtual IAST standard-state fugacity with the positive fugacity range of its pure-component fit.
