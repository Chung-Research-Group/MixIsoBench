# Two-dimensional equations of state

Workflows `EOS2D_vdW` and `EOS2D_ZGR` describe the adsorbed phase as a mobile two-dimensional fluid. The other families describe sites, layers or a solution.

## Equations

The equation of state is the general form of [Zhou, Hall, Gasem and Robinson](https://doi.org/10.1021/ie00029a026) with U = W = 0:

$$\left[A\pi + \alpha\omega^{2}\right]\left[1-(\beta\omega)^{m}\right]=\omega RT$$

ω is the total loading, π the spreading pressure and A the specific area. α is the attraction and β the covolume. The reciprocal of β is the limiting loading. `EOS2D_vdW` uses m = 1, the two-dimensional van der Waals equation. `EOS2D_ZGR` uses m = 1/3.

The mixture parameters are α = Σᵢ Σⱼ xᵢ xⱼ αᵢⱼ and β = Σᵢ Σⱼ xᵢ xⱼ βᵢⱼ, with αᵢⱼ = (αᵢ + αⱼ)/2 and βᵢⱼ = (βᵢ βⱼ)^½. The binary interaction parameters are zero, thus the mixture calculation uses only the pure fits.

The Helmholtz energy of this equation gives one equilibrium equation for each gas, with θ = βω and aᵢⱼ = 2αᵢⱼ/(ART):

$$\ln(k_i f_i)=\ln\omega_i-\frac{1}{m}\ln\left(1-\theta^{m}\right)+\frac{\theta^{m}}{1-\theta^{m}}\left(\frac{2\sum_j x_j\beta_{ij}}{\beta}-1\right)-\sum_j a_{ij}\,\omega_j$$

kᵢ is the Henry coefficient. For one gas and m = 1 this is the Hill–de Boer isotherm.

## Inputs and fit

Each pure isotherm gives k, β and a at one temperature. The fit keeps a/β below 98% of the two-dimensional critical value (27/4 for m = 1). Thus the pure isotherm has no condensation step. A negative a is permitted. The fit stops if the isotherm is almost a line, because then the data do not identify β.

## Checks

- The derivatives of ln fᵢ agree with finite differences, and ∂ωᵢ/∂ln fⱼ = ∂ωⱼ/∂ln fᵢ for the calculated loadings.
- The pure limit, the Henry limit, two identical gases and the component order give the correct results.
- With a = 0 and equal covolumes, the adsorbed composition is xᵢ = kᵢfᵢ / Σ kⱼfⱼ.

## Limits

- The general equation, the values of m and the rule for αᵢⱼ are from the open [project report](https://www.osti.gov/servlets/purl/812559) of the same group. The rule for βᵢⱼ is not legible in that report. The geometric mean is not yet checked against the 1994 paper. The arithmetic mean is available in the code (`COVOLUME_RULES`). For CO₂/N₂ on CALF-20 at 25 °C (seven measured states at 0.97 bar), the change from the geometric to the arithmetic mean changes the mean error of the CO₂ loading from 2.7% to 2.6% for m = 1 and from 10.1% to 2.7% for m = 1/3.
- The equilibrium equation is a derivation from the equation of state and the mixing rules. It is not a copy of the equation printed in the paper.
- The calculation follows the low-density branch from the Henry limit. It stops at the limit of local stability and gives no result after a two-dimensional phase change.
- The cubic forms with U or W different from zero (Soave–Redlich–Kwong, Peng–Robinson) are not included.
