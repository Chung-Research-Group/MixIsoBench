# Cook–Basmadjian equal-loading correlation

This note covers the workflow `Cook_Basmadjian`. The [original paper](https://doi.org/10.1002/cjce.5450430208) estimates binary adsorption from the pure-component pressures at equal adsorbed volume. MixIsoBench implements the linear-volume version of [Danner, section 5.4.6, Eqs. 5.31–5.36](https://preserve.lehigh.edu/system/files/derivatives/coverpage/427064.pdf).

## Equations

At total pressure P, the pure-component tables give the endpoint loadings v1 and v2. At each endpoint vj, the logarithm of the limiting relative volatility aj is the integral of ln[p1(v)/p2(v)] from zero to vj, divided by vj.

Let z go from zero at pure component 1 to one at pure component 2. The two straight lines on the plot of the logarithmic pressure ratio give x1 = y1 exp(−z a2) and x2 = y2 exp[(1−z)a1]. The solution of x1+x2=1 gives z, the total loading (1−z)v1+zv2 and the component loadings. Here a1 and a2 are the logarithms of the two limiting relative volatilities. If the two pure-component curves are identical, the adsorbed and gas-phase compositions are equal.

## Inputs

The workflow uses the two pure-component tables directly. It does not fit an equation. The tabulated pure-component loadings must increase strictly with pressure, so that the inverse functions exist. The implementation uses linear interpolation and joins the lowest positive-pressure point to the origin. It integrates the log pressures over each segment.

The experimental construction uses gas volumes at standard conditions. The conversion factor is the same for the two species, thus the program can use mol/kg directly.

## Checks against the source

For O₂/CO on zeolite 5A at 760 mmHg and −200 °F, the measured O₂ isotherm and the pressure-ratio curve of Danner's worked example give the two limiting relative volatilities, 29.51 and 28.51, within 2.5%. This checks the graphical construction against Table 5.2. [Danner, Fig. 5.16 and Appendix A](https://preserve.lehigh.edu/system/files/derivatives/coverpage/427064.pdf)

## Limits

- The calculation assumes an ideal gas and monolayer adsorption.
- The construction uses a single monotonic branch and rejects ambiguous branches. Opposite limiting log-volatilities can occur together with intersecting pure-component curves and azeotropy.
- The calculation omits pressures and inverse loadings outside the supplied tables. One curve can have to reach the pure-component loading of the other gas at the specified total pressure, even when both curves span that pressure.
- Sparse unary points joined by straight lines can give a different result, especially where the pressure ratio changes rapidly near zero loading.
