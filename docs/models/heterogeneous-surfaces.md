# Heterogeneous adsorption surfaces

This note covers two workflows: `AHEL_uniform` (analytical heterogeneous extended Langmuir) and `HIAS_binomial` (heterogeneous ideal adsorbed solution). Both take two pure-component isotherms measured at the same temperature. Both use a fixed rule to match the energies that each gas samples on the same surface. The pure-component isotherms determine the marginal adsorption behaviour. Binary experiments can test the adopted site matching.

## Equations

### Analytical heterogeneous extended Langmuir

`AHEL_uniform` uses the analytical, single-temperature case of the heterogeneous extended Langmuir model of Kapoor, Ritter and Yang. On each patch of a uniform distribution, the two local affinities are $b_i\exp(su)$, where $u$ goes from −1 to 1. Gas 1 and gas 2 see the same energy order. If $A=\sum_j b_j f_j$, the integrated loading is

$$
q_i=m_i\frac{b_i f_i}{A}\,
  \frac{\ln(1+A e^s)-\ln(1+A e^{-s})}{2s}.
$$

At zero width this equation becomes extended Langmuir. The two capacities can be different. [Kapoor et al., Langmuir (1990)](https://doi.org/10.1021/la00093a022)

The same paper describes a general HEL calculation with pure-component data at two or more temperatures. At a known temperature, `hel_patch_average(f, capacities, affinities, weights)` calculates the local extended Langmuir integral directly from independently specified patch affinities and weights. It calculates sums over discrete joint patches, including the quadrature of a continuous distribution. The CLI fits only the analytical common-width case.

### Heterogeneous ideal adsorbed solution

`HIAS_binomial` follows Valenzuela et al. Each gas has a saturation capacity $m_i$ and a series of local Langmuir affinities. At integer energy index $j$,

$$
\ln b_{ij}=\ln b_{i0}+j\,\Delta\epsilon_i/(RT).
$$

The discrete energy probabilities come from a 40-trial binomial distribution. The distribution is truncated after $k_i^*$ and normalized over the retained sites. At zero spacing the model becomes the single-site Langmuir equation, and the cutoff has no meaning.

Energy quantiles are matched in ascending order for the two gases. Each paired patch has its own ideal adsorbed solution, and the patch fractions weight the average component loadings. For a patch with local reduced spreading pressure $\psi$, the pure reference fugacities satisfy $f_i^0=[\exp(\psi/m_i)-1]/b_{ij}$. [Valenzuela et al., AIChE Journal (1988)](https://doi.org/10.1002/aic.690340306)

## Inputs

Fugacities are in bar and absolute loadings in mol/kg. The nonlinear fits minimize the squared residuals in absolute loading.

- `AHEL_uniform` fits two capacities $m_i$, two central affinities $b_i$ and one common log-affinity half-width $s$.
- `HIAS_binomial` fixes the binomial probability at 0.30. This is the value that Tables A1 and A2 of the original work give for every gas. The original model permits other probabilities. For each pure-component isotherm the routine tries $k_i^*=1,\ldots,40$, fits the capacity, the base affinity and the energy spacing, and keeps a least-squares solution.

The numerical search in `src/mixture_isotherms/langmuir/heterogeneous.py` has these limits:

- For AHEL the shared half-width is from 0 to 30.
- For the fixed-skew HIAS the energy spacing is from 0 to 12 in units of $RT$.
- For both, the relative log-capacity search goes from −12 to 18, relative to the maximum measured loading of each gas.
- The optimized log-affinity coordinate goes from −35 to 35, with the fugacity normalized to the geometric mean of the sampled positive fugacities. HIAS centres this coordinate on the mean energy index.

## Checks against the source

Run `python -m pytest tests/test_heterogeneous.py`. The tests integrate AHEL numerically. They compare the HIAS patch loadings with the scalar IAST solver at the published H-mordenite parameters. They also check the pure-component limits, the invariance to gas order and a cross derivative at a mixture composition for HIAS. The printed propane parameters in Table A1 give $\sigma/(RT)=6.19405$; the table gives 6.193. The regression test keeps this small difference.

## Limits

- When the two AHEL capacities are different, the cross derivatives of the species loadings are usually different. Thus this implementation makes no general claim of reciprocity for AHEL.
- The AHEL extrapolation flag compares the component partial fugacities with the corresponding pure input ranges.
- A HIAS prediction has an extrapolation flag if **any** paired patch of positive numerical weight needs a pure reference fugacity outside the supplied range of a gas that is present. A patch with a small weight can set this strict flag.
- The fitted HIAS distributions describe the data at one temperature. They do not give a unique microscopic site assignment.
