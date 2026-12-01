# Fitting occupancy and site models

This note covers the 27 workflows of `mixture_isotherms.cohort`: `EL_free`, `EL_common`, `LRC_free`, `LRC_consistent`, `Toth_common_exponent_free_q`, `Toth_consistent`, `BET_free`, `BET_common`, `DSL_common_aligned`, `DSL_common_crossed`, `DSL_common_EES`, `DBET_free_aligned`, `DBET_free_crossed`, `DBET_common_aligned`, `DBET_common_crossed`, `DBET_common_EES`, `dsEL_P1`, `dsEL_P2`, `dsEL_arithmetic`, `dsEL_geometric`, `LV2`, `multisite_Langmuir`, `IAST_S`, `SIAST_DSL_aligned`, `SIAST_DSL_crossed`, `SEI_DSL_aligned` and `SEI_DSL_crossed`. Each takes two measured absolute pure-component isotherms at one temperature.

## Equations

The [workflow registry](../../src/mixture_isotherms/data/workflows.csv) and the [catalogue](../workflows.md) give the equation source of each workflow. The table gives what each group fits or pairs.

| Workflows | What is fitted or paired |
| --- | --- |
| EL, LRC, competitive Toth | Independent or shared capacities in extended Langmuir. The constrained LRC fit shares the ratio of capacity to Sips exponent. Both competitive Toth fits share one exponent, and one also shares the capacity. |
| Single- and dual-site BET | First- and higher-layer affinities for each site term. |
| Shared-capacity dual-site Langmuir and dual-site BET | Each paired term shares its capacity across the gases. Aligned routes pair the higher-strength terms of the two gases. Crossed routes pair the higher-strength term of one gas with the lower-strength term of the other. Strength is the first-layer affinity for Langmuir, and the first- minus higher-layer affinity for BET. The EES option gives **the second gas** identical first-layer affinities on the two terms and uses zero higher-layer affinity for that gas in BET. |
| Size-corrected extended Langmuir, LeVan–Vermeulen | Fit each pure gas to a Langmuir isotherm. Calculate the two filling orders, their fixed arithmetic or geometric mean, or the two-term LeVan–Vermeulen expression. |
| Multisite Langmuir | Fit a common site capacity and component-specific affinities and occupancies. |
| IAST with Sips, segregated IAST, segregated explicit model | For Sips, solve for equal spreading pressures. For the segregated models, fit DSL isotherms and add the two paired site contributions. In each site, use IAST or the size-corrected rule with increasing capacity. |

## Inputs

Use the same loading basis (mol/kg) and the same component fugacity unit (bar) for the two gases. The fit uses absolute-loading residuals at each supplied positive fugacity. In a joint regression, the residuals of each gas are divided by the Euclidean norm of the observed loadings of that gas.

- The BET fits keep the higher-layer affinity below 0.95 divided by the maximum input fugacity.
- The multisite Langmuir fit allows continuous occupancies between 1 and 20.

The trained callable takes one pair of component fugacities. It returns the two equilibrium loadings and an extrapolation flag.

```python
import numpy as np
from mixture_isotherms.cohort import train

f = np.array([0.05, 0.2, 1.0, 4.0])
pure = [(f, 2 * f / (1 + f)), (f, 2 * 0.4 * f / (1 + 0.4 * f))]
model = train("EL_common", pure)
q1, q2, outside = model((0.2, 0.8))
```

## Checks against the source

The saved-plane [benchmark](../paper-benchmark.md) reproduces the archived predictions with the original fits. A new regression on user data can give different parameters.

## Limits

- The BET mixture equation has a pole when the sum of the higher-layer affinity times the component fugacity reaches one.
- In a two-term pure isotherm, a good fit can leave the parameters of the individual terms poorly determined.
- Aligned and crossed routes are predefined hypotheses. An independent mixture measurement is necessary to find which one better describes a particular adsorbent.
- For explicit mixing rules, the extrapolation flag compares the positive component fugacities with their pure-data ranges. For IAST, it checks the hypothetical pure-component fugacities at the solution spreading pressure, for both sites when applicable. The flag does not test the stability of the response matrix or the accuracy of the prediction.
- A BET pole, a negative predicted loading or a nonfinite solution raises an error.
