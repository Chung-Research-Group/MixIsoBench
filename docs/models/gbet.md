# Mixed-gas generalized BET

Hamid and Chen treat competition and nonideal mixing in the first layer with an area-based adsorption NRTL expression. Successive layers grow in proportion to the surface covered by the preceding layer. Their composition is the incipient liquid composition at the dew point of the gas. [Original paper](https://doi.org/10.1021/acs.iecr.4c00666), [calculation and fitting algorithm, Fig. S2](https://doi.org/10.1021/acs.iecr.4c00666.s001)

`gBET_VLE` takes two partial **pressures** in bar. At fixed temperature and gas composition, supply the physical dew pressure, the incipient liquid mole fractions, and the factor η that converts the bulk dew pressure to its effective value at the surface. Supply each adsorbate’s intrinsic affinity (bar⁻¹), gas–vacancy interaction parameter and molecular area relative to the vacancy area, plus the vacancy capacity (mol/kg) and the gas–gas interaction parameter. The parameters and gas order must match the VLE calculation. At a pure endpoint use the pure saturation pressure and the unary η. Comparison against experiments requires separate component loading observations.

Set $r=P/(\eta P_{\rm dew})$. Dividing the monolayer area balances by $1-r$ gives the generalized Langmuir equations evaluated at $p_i/(1-r)$; these arguments apply only inside the monolayer solve. If $n_i^\circ$ are the resulting monolayer amounts, $a_i$ the area ratios, and $x_i^*$ the incipient liquid mole fractions, the total amount is

$$ n_i=n_i^\circ+x_i^*\frac{r}{1-r}\frac{\sum_j a_j n_j^\circ}{\sum_j a_j x_j^*}. $$

These expressions are equivalent to Eqs. 30–33. Missing dew points, bulk two-phase states and divergent multilayer series cannot supply a single-vapour prediction. No binary fit or vapour–liquid equilibrium model is inferred from two pure adsorption curves. [Equations and physical inputs](https://doi.org/10.1021/acs.langmuir.4c02579)

The [anatase example](../../examples/special/gbet_anatase) compares O₂ and N₂ predictions against published curves and reports how the vacancy area was recovered from the pure curves. Tests separately solve the simultaneous area-balance equations and recover the classical unary BET limit for equal areas and ideal mixing.
