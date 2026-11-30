# Heterogeneous adsorption surfaces

Both workflows take two pure-component isotherms measured at the same temperature. Fugacities are in bar and absolute loadings in mol/kg. They use a fixed rule for matching the energies sampled by each gas on the same surface. Pure isotherms determine marginal adsorption behavior. Binary experiments can test the adopted site matching.

## Analytical heterogeneous extended Langmuir

`AHEL_uniform` uses the analytical, single-temperature case of the heterogeneous extended Langmuir model of Kapoor, Ritter and Yang. On each patch of a uniform distribution, the two local affinities are $b_i\exp(su)$, where $u$ runs from −1 to 1. The fit estimates two capacities $m_i$, two central affinities $b_i$ and one common log-affinity half-width $s$. Gas 1 and gas 2 see the same energy ordering. If $A=\sum_j b_j f_j$, the integrated loading is

$$
q_i=m_i\frac{b_i f_i}{A}\,
  \frac{\ln(1+A e^s)-\ln(1+A e^{-s})}{2s}.
$$

At zero width this reduces to extended Langmuir. The two capacities can differ. In this case the cross derivatives of the species loadings generally differ, so this implementation makes no general reciprocity claim for AHEL. Its extrapolation flag checks component partial fugacities against the corresponding pure input ranges. [Kapoor et al., Langmuir (1990)](https://doi.org/10.1021/la00093a022)

The same paper describes a general HEL calculation using pure data at two or more temperatures. At a known temperature, callers with independently specified patch affinities and weights can directly evaluate the local extended Langmuir integral as `hel_patch_average(f, capacities, affinities, weights)`. It evaluates sums over discrete joint patches, including quadrature of a continuous distribution. The CLI fits the analytical common-width case.

## Heterogeneous ideal adsorbed solution

`HIAS_binomial` follows Valenzuela et al. Each gas has a saturation capacity $m_i$ and a series of local Langmuir affinities. At integer energy index $j$,

$$
\ln b_{ij}=\ln b_{i0}+j\,\Delta\epsilon_i/(RT).
$$

The discrete energy probabilities come from a 40-trial binomial distribution truncated after $k_i^*$ and normalized over the retained sites. Our fitting procedure fixes the binomial probability at 0.30, which is the value reported for every gas in Tables A1 and A2 of the original work. The original model permits other probabilities. For each pure isotherm the routine tests $k_i^*=1,\ldots,40$, fits capacity, base affinity and energy spacing, and retains a least-squares solution. At zero spacing the model reduces to the single-site Langmuir equation and the cutoff loses meaning. The fitted distributions describe the data at one temperature and carry no unique microscopic site assignment.

Energy quantiles are matched in ascending order for both gases. Each paired patch has its own ideal adsorbed solution, and the patch fractions weight the average component loadings. For a patch with local reduced spreading pressure $\psi$, the pure reference fugacities satisfy $f_i^0=[\exp(\psi/m_i)-1]/b_{ij}$. A prediction carries an extrapolation flag if **any** paired patch of positive numerical weight requires a pure reference fugacity outside the supplied range of a present gas. This strict flag can be set by a patch with a small weight. [Valenzuela et al., AIChE Journal (1988)](https://doi.org/10.1002/aic.690340306)

## Reproducibility

The nonlinear fits minimize squared residuals in absolute loading. The following limits describe the numerical search in `heterogeneous.py`. For AHEL the shared half-width spans 0–30. For the fixed-skew HIAS the energy spacing spans 0–12 in units of $RT$. Both use a relative log-capacity search from −12 to 18 referenced to the maximum measured loading of each gas. The optimized log-affinity coordinate spans −35 to 35 with fugacity normalized to the geometric mean of the sampled positive fugacities. HIAS centers this coordinate on the mean energy index.

Run `python -m pytest tests/test_heterogeneous.py`. The tests integrate AHEL numerically and compare HIAS patch loadings to the existing scalar IAST solver at published H-mordenite parameters. They also check pure limits, gas-order invariance and a mixed-state cross derivative for HIAS. The printed propane parameters in Table A1 give $\sigma/(RT)=6.19405$; the table lists 6.193. This small discrepancy is retained in the regression test.
