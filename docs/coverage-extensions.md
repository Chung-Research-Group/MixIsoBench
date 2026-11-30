# Heterogeneous surfaces, site inventories and vacancies

These workflows test different descriptions of competition using the same pure isotherm inputs as the other families. [Full catalogue](workflows.md)

| Model | What determines competition | Inputs and comparison |
| --- | --- | --- |
| Multiregion extended Langmuir (MREL) | Only components that can reach a given region compete in it. Region capacities follow from the pure Langmuir capacities. | Hold the two pure Langmuir curves fixed when comparing with extended Langmuir. [Model and validation](multiregion.md) |
| Multiregion multisite Langmuir (MR-MSL) | Each molecule occupies several sites. The number of sites accessible to a species is the product of its pure saturation capacity and its site occupancy. | Independent multisite fits supply the two site inventories. Equal inventories reduce to common-inventory multisite Langmuir. [Bai, Deng and Yang](https://doi.org/10.1021/la020838v) |
| Heterogeneous extended Langmuir (HEL) | Average local competitive Langmuir equilibria using the joint distribution of site affinities. | Use `AHEL_uniform` for the single-temperature analytic case with a common distribution width. A general joint distribution can be supplied to the Python quadrature function. [Assumptions and API](heterogeneous-surfaces.md) |
| Heterogeneous ideal adsorbed solution (HIAS) | Each group of sites obeys local IAST. The local adsorbed compositions can differ. | `HIAS_binomial` uses pure isotherms and pairs sites at the same energy quantile. A homogeneous limit can coincide with ordinary IAST. [Assumptions and API](heterogeneous-surfaces.md) |
| Vacancy solution model with aNRTL (VSM–aNRTL) | The two adsorbates and vacancies form a solution. Interaction parameters from the pure systems determine the unlike interaction. | Compare with Wilson VST on the same pure observations. The present model also differs from the adsorbate-only AST–aNRTL calculation. [Santos et al.](https://doi.org/10.1016/j.seppur.2024.127000) |
| Co-adsorption mean-field theory (CAMT) | Fractional site occupancy sets the lateral interaction. The predictive form uses the geometric mean for the unlike interaction. | `CAMT_GM` requires a common molar inventory of singly occupied sites (`--site-capacity`, mol/kg). The implemented branch assumes a single stable adsorbed phase. [Kundu, Sillar and Sauer](https://doi.org/10.1039/C9SC03008E) |

[CAMT and VSM–aNRTL validation](camt-vsm-anrtl.md) · [Adsorbed solution theories](workflows.md#adsorbed-solution-theories)
