# Mixed-gas generalized BET

This note covers the workflow `gBET_VLE`. Hamid and Chen treat competition and nonideal mixing in the first layer with an area-based adsorption NRTL expression. [Original paper](https://doi.org/10.1021/acs.iecr.4c00666), [calculation and fitting algorithm, Fig. S2](https://doi.org/10.1021/acs.iecr.4c00666.s001)

## Equations

Successive layers grow in proportion to the surface that the preceding layer covers. The composition of the higher layers is the incipient liquid composition at the dew point of the gas.

Set $r=P/(\eta P_{\rm dew})$. Division of the monolayer area balances by $1-r$ gives the generalized Langmuir equations at $p_i/(1-r)$. These arguments apply only inside the monolayer solution. Let $n_i^\circ$ be the resulting monolayer amounts, $a_i$ the area ratios and $x_i^*$ the incipient liquid mole fractions. The total amount is

$$ n_i=n_i^\circ+x_i^*\frac{r}{1-r}\frac{\sum_j a_j n_j^\circ}{\sum_j a_j x_j^*}. $$

These expressions are equivalent to Eqs. 30–33. [Equations and physical inputs](https://doi.org/10.1021/acs.langmuir.4c02579)

## Inputs

`gBET_VLE` takes two partial **pressures** in bar. At fixed temperature and gas composition, supply:

- the physical dew pressure and the incipient liquid mole fractions,
- the factor η that converts the bulk dew pressure to its effective value at the surface,
- for each adsorbate, the intrinsic affinity (bar⁻¹), the gas–vacancy interaction parameter and the molecular area relative to the vacancy area,
- the vacancy capacity (mol/kg) and the gas–gas interaction parameter.

The parameters and the gas order must agree with the VLE calculation. At a pure endpoint, use the pure saturation pressure and the unary η. In the CLI, supply these values in a JSON file with `--gbet-input`.

## Checks against the source

The O₂/N₂ example on anatase is at 78.2 K. It checks the code against the published calculation. Graph readings have finite precision.

The [anatase example](../../examples/special/gbet_anatase) compares O₂ and N₂ predictions against published curves and reports how the vacancy area was recovered from the pure-component curves. Tests separately solve the simultaneous area-balance equations and recover the classical unary BET limit for equal areas and ideal mixing.

## Limits

- Missing dew points, bulk two-phase states and divergent multilayer series cannot give a single-vapour prediction.
- The workflow does not infer a binary fit or a vapour–liquid equilibrium model from two pure adsorption curves.
- The supplied binary parameters can come from a fit to mixture data.
- A comparison with experiments needs separate observations of the component loadings.
