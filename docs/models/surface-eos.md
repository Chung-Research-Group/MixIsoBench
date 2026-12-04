# Two-dimensional equations of state

This note covers five workflows: `EOS2D_vdW`, `EOS2D_Eyring`, `EOS2D_ZGR`, `EOS2D_SRK` and `EOS2D_PR`. They describe the adsorbed phase as a mobile two-dimensional fluid. The other families describe sites, layers or a solution. The family of surface equations of state also has `Franses_SPT` and `Nitta_mobile`; see [workflows from the second literature search](literature-workflows.md#mobile-adsorbed-phase).

## Equations

The equations are from [Zhou, Hall, Gasem and Robinson](https://doi.org/10.1021/ie00029a026). The general equation of state is eq 5 of the paper:

$$\left[A\pi + \frac{\alpha\omega^{2}}{1+U\beta\omega+W(\beta\omega)^{2}}\right]\left[1-(\beta\omega)^{m}\right]=\omega RT$$

ω is the total loading, π the spreading pressure and A the specific area. α is the attraction and β the covolume. The reciprocal of β is the limiting loading.

| Workflow | Form in the paper | m | U | W |
| --- | --- | ---: | ---: | ---: |
| `EOS2D_vdW` | van der Waals | 1 | 0 | 0 |
| `EOS2D_Eyring` | Eyring | 1/2 | 0 | 0 |
| `EOS2D_ZGR` | EOS-S (ZGR in later reports) | 1/3 | 0 | 0 |
| `EOS2D_SRK` | Soave–Redlich–Kwong | 1 | 1 | 0 |
| `EOS2D_PR` | Peng–Robinson | 1 | 2 | −1 |

The mixing rules are eqs 6 to 9: α = Σᵢ Σⱼ xᵢ xⱼ αᵢⱼ and β = Σᵢ Σⱼ xᵢ xⱼ βᵢⱼ, with αᵢⱼ = (αᵢ + αⱼ)/2 and βᵢⱼ = (βᵢ βⱼ)^½. The paper uses the arithmetic mean for α because the fitted α of the two gases can have opposite signs. It uses the geometric mean for β because a smaller mixture covolume gives a larger total loading. The binary interaction parameters are zero. The paper calls this the predictive mode. Thus the mixture calculation uses only the pure-component fits.

The equilibrium equation of each gas is eqs 15 to 17 of the paper (eq 19 for U = W = 0). With θ = βω, cᵢ = 2Σⱼxⱼβᵢⱼ/β − 1, a = 2α/(ART) and G(θ) = ∫₀^θ ds/(1 + Us + Ws²):

$$\ln(k_i f_i)=\ln\omega_i-\frac{1}{m}\ln\left(1-\theta^{m}\right)+\frac{\theta^{m}}{1-\theta^{m}}\,c_i-\frac{1}{2\beta}\left[(a_i+a)\,G+a\,c_i\,(\theta G'-G)\right]$$

kᵢ is the Henry coefficient. For one gas and the van der Waals form this is the Hill–de Boer isotherm. [Hoory and Prausnitz](https://doi.org/10.1016/0009-2509(67)80166-0) used the van der Waals form with a linear rule for β.

## Inputs

Each pure-component isotherm gives k, β and a at one temperature. The fit keeps a/β below 98% of the two-dimensional critical value (27/4 for the van der Waals form). Thus the pure-component isotherm has no condensation step. A negative a is permitted, as in the paper. The fit stops if the isotherm is almost a line, because then the data do not identify β.

## Checks against the source

- The code gives the same ln fᵢ as the printed eqs 15 to 17 and 19, for the five forms.
- The derivatives of ln fᵢ agree with finite differences, and ∂ωᵢ/∂ln fⱼ = ∂ωⱼ/∂ln fᵢ for the calculated loadings.
- The pure-component limit, the Henry limit, two identical gases and the component order give the correct results.

## Limits

- The five workflows are one model. They have one enter the consensus.
- The correlative mode of the paper, with Cᵢⱼ or Dᵢⱼ fitted to binary data, is not included.
- The calculation follows the low-density branch from the Henry limit. It stops at the limit of local stability and gives no result after a two-dimensional phase change.
- The pure-component fit uses loading residuals at one temperature. The regression of the paper is not reproduced.
