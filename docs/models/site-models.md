# Site and occupancy models

This note covers the 30 workflows of `mixture_isotherms.langmuir.cohort`: `EL_free`, `EL_common`, `LRC_free`, `LRC_consistent`, `Toth_common_exponent_free_q`, `Toth_consistent`, `BET_free`, `BET_common`, `DSL_common_aligned`, `DSL_common_crossed`, `DSL_common_EES`, `DBET_free_aligned`, `DBET_free_crossed`, `DBET_common_aligned`, `DBET_common_crossed`, `DBET_common_EES`, `dsEL_P1`, `dsEL_P2`, `dsEL_arithmetic`, `dsEL_geometric`, `LV2`, `multisite_Langmuir`, `IAST_S`, `SIAST_DSL_aligned`, `SIAST_DSL_crossed`, `SEI_DSL_aligned`, `SEI_DSL_crossed`, `DSL_sequential_EES`, `DSL_sequential_PP` and `DSL_sequential_PN`. Each takes two measured absolute pure-component isotherms at one temperature.

## Equations

The [workflow table of the library](../../src/mixture_isotherms/data/workflows.csv) and the [catalogue](../workflows.md) give the equation source of each workflow. The table gives what each group fits or pairs.

| Workflows | What is fitted or paired |
| --- | --- |
| EL, LRC, competitive Toth | Independent or shared capacities in extended Langmuir. The constrained LRC fit shares the ratio of capacity to Sips exponent. Both competitive Toth fits share one exponent, and one also shares the capacity. |
| Single- and dual-site BET | First- and higher-layer affinities for each site term. |
| Shared-capacity dual-site Langmuir and dual-site BET | Each paired term shares its capacity across the gases. Aligned routes pair the higher-strength terms of the two gases (a perfect positive correlation of the site energies). Crossed routes pair the higher-strength term of one gas with the lower-strength term of the other (a perfect negative correlation). Strength is the first-layer affinity for Langmuir, and the first- minus higher-layer affinity for BET. The EES option gives **the second gas** identical first-layer affinities on the two terms and uses zero higher-layer affinity for that gas in BET. |
| Sequential dual-site Langmuir | Fit the DSL isotherm of the gas with the larger Henry constant. Then fit the other gas to a Langmuir isotherm. Its capacity is the total capacity of the first gas, and only its affinity is fitted. EES puts the other gas on the two sites with the site capacities of the first gas. PP puts the total capacity on the site with the larger affinity. PN puts it on the site with the smaller affinity. This is the procedure of [Nguyen et al. (2022)](https://doi.org/10.1016/j.cej.2022.136263). |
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
from mixture_isotherms.langmuir.cohort import train

f = np.array([0.05, 0.2, 1.0, 4.0])
pure = [(f, 2 * f / (1 + f)), (f, 2 * 0.4 * f / (1 + 0.4 * f))]
model = train("EL_common", pure)
q1, q2, outside = model((0.2, 0.8))
```

## Two sites that the data do not separate

The independent dual-site fits (`DSL`, used by `DSL_free_*`, `SIAST_DSL_*`, `SEI_DSL_*` and `IAST_DSL`, and `DBET`, used by `DBET_free_*`) apply one fixed rule. The rule applies only when the pure-component data show one site:

- the coverage curves of the two terms, each divided by its capacity, differ by less than 0.1% over the fitted fugacities (the two affinities are equal), or
- one term gives less than 0.1% of the loading at every fitted fugacity.

Then each of the two sites gets half of the capacity and the same affinity. Two terms with the same curve keep their total capacity and get the capacity-weighted affinity (and, for BET, the capacity-weighted higher-layer affinity); this keeps the Henry constant. A negligible term is removed. In all other cases the fit is not changed. The code is `models.SAME_SITE` and `models.one_site`.

**Why the rule exists.** When the data show one site, the pure-component isotherm fixes only the total capacity, so the split between the two sites is arbitrary. The least-squares solver then stops at a split that depends on the numpy and scipy versions. The split does not change the pure-component isotherm or the IAST workflows. It does change every workflow that pairs the sites of the two gases. With two identical sites, the aligned and the crossed pairings give the same loading of that gas, which is the only result that the pure-component data support.

**When it applies.** It applies when the isotherm is nearly linear over the data, so that no nonlinearity distinguishes two sites, as for N₂ on CALF-20 at all five temperatures (b f_max = 0.03 at 298.15 K). It can also apply to a gas with a curved isotherm if the best dual-site fit is one Langmuir term, as for CO₂ on CALF-20 at 333.15 K and 353.15 K. For an isotherm with two distinguishable sites, such as CO₂ on CALF-20 at 298.15 K, the rule does not apply.

**Example.** For N₂ on CALF-20 (`examples/calf20_co2_n2`, 298.15 K), both fitted affinities were 0.02452 1/bar, and the capacities summed to 10.28 mol/kg. The split depended on the environment:

| Environment | Capacities of the two sites (mol/kg) |
| --- | --- |
| CPython, numpy 2.5, scipy 1.18 | 1.25 and 9.03 |
| CPython, numpy 2.2.5, scipy 1.14.1 | 9.03 and 1.25 |
| Workbench (Pyodide 0.29.5) | 0.81 and 9.47 |

With these splits the N₂ loading of the aligned and the crossed pairings differed by up to a factor of 4.6 at the same pressure and composition. With the rule, both N₂ sites have 5.14 mol/kg, and the aligned and crossed routes give the same N₂ loading. On the 7 binary data points of the example, the mean absolute N₂ error of the independent-capacity pairing workflows (`DSL_free_*`, `SIAST_DSL_*`, `SEI_DSL_*`, `DBET_free_*`) changed from 38–68% to 5.8–10.5%. The CO₂ errors of the DSL workflows changed by less than 0.4 percentage points. The shared-capacity workflows (`DSL_common_*`, `DBET_common_*`) changed by less than 0.01%. A smaller error does not show that the rule is correct: the rule only removes a choice that the data do not make.

**Why the low-pressure region cannot separate the sites.** In the Henry's law region a dual-site isotherm is (q₁ b₁ + q₂ b₂) f. The data in that region give only this sum. Two affinities can be found only from the nonlinearity of the isotherm. A nearly linear isotherm has no measurable nonlinearity, so a correction from the low-pressure data would add an assumption, not information.

## Checks against the source

The saved-plane [benchmark](../guides/paper-benchmark.md) reproduces the archived predictions with the original fits. A new regression on user data can give different parameters.

## Limits

- The BET mixture loading diverges when the sum of the higher-layer affinity times the component fugacity reaches one.
- In a two-term pure-component isotherm, a good fit can leave the parameters of the individual terms poorly determined.
- Aligned and crossed routes are predefined hypotheses. An independent mixture measurement is necessary to find which one better describes a particular adsorbent.
- For explicit mixing rules, the extrapolation flag compares the positive component fugacities with their pure-data ranges. For IAST, it checks the hypothetical pure-component fugacities at the solution spreading pressure, for both sites when applicable. The flag does not test the stability of the Jacobian matrix or the accuracy of the prediction.
- A divergent BET loading, a negative predicted loading or a nonfinite solution raises an error.
