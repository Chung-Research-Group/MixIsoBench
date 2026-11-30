# Fitting occupancy and site models

These 27 workflows take two measured absolute pure-component isotherms at one temperature. Use the same loading basis (mol/kg) and component fugacity unit (bar) for both gases. The model-specific equations and published sources are identified in the [workflow registry](../../src/mixture_isotherms/data/workflows.csv). The saved-plane [benchmark](../paper-benchmark.md) reproduces archived predictions with the original fits. A fresh regression on user data can give different parameters.

| Workflows | What is fitted or paired |
| --- | --- |
| EL, LRC, competitive Toth | Independent or shared capacities in extended Langmuir. The constrained LRC fit shares the ratio of capacity to Sips exponent. Both competitive Toth fits share one exponent, and one also shares the capacity. |
| Single- and dual-site BET | First- and higher-layer affinities for each site term. The fit bounds the higher-layer affinity below 0.95 divided by the maximum input fugacity. The mixture equation also has a pole when the sum of higher-layer affinity times component fugacity reaches one. |
| Shared-capacity dual-site Langmuir and dual-site BET | Each paired term shares its capacity across gases. Aligned routes pair the higher-strength terms of both gases. Crossed routes pair one gas's higher-strength term with the other's lower-strength term. Strength is the first-layer affinity for Langmuir and the first- minus higher-layer affinity for BET. The EES option gives **the second gas** identical first-layer affinities on the two terms and uses zero higher-layer affinity for that gas in BET. |
| Size-corrected extended Langmuir, LeVan–Vermeulen | Fit each pure gas to a Langmuir isotherm. Evaluate the two filling orders, their fixed arithmetic or geometric mean, or the two-term LeVan–Vermeulen expression. |
| Multisite Langmuir | Fit a common site capacity and component-specific affinities and occupancies. This implementation allows continuous occupancies between 1 and 20. |
| IAST with Sips, segregated IAST, segregated explicit model | For Sips, solve equal spreading pressures. For segregated models, fit DSL isotherms and sum the two paired site contributions. Within each site use IAST or the increasing-capacity size-corrected rule. |

The fit uses absolute-loading residuals at each supplied positive fugacity. In a joint regression, residuals for each gas are divided by the Euclidean norm of that gas's observed loadings. In a two-term pure isotherm, a good fit may leave individual term parameters poorly determined. Aligned and crossed routes are predefined hypotheses. An independent mixture measurement is needed to tell which better describes a particular adsorbent.

The callable takes one pair of component fugacities and returns the two equilibrium loadings and an extrapolation flag. For explicit mixing rules it checks the positive component fugacities against their pure-data ranges. For IAST it checks the hypothetical pure-component fugacities at the solution spreading pressure, for both sites when applicable. A BET pole, negative predicted loading or nonfinite solution raises an error. The extrapolation flag does not test response-matrix stability or prediction accuracy.

```python
import numpy as np
from mixture_isotherms.cohort import train

f = np.array([0.05, 0.2, 1.0, 4.0])
pure = [(f, 2 * f / (1 + f)), (f, 2 * 0.4 * f / (1 + 0.4 * f))]
model = train("EL_common", pure)
q1, q2, outside = model((0.2, 0.8))
```
