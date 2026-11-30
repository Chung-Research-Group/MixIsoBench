# CO₂ adsorption on prehydrated zeolite 13X

Use this correlation when the **initial amount of adsorbed water is known**. Its inputs are temperature (K), CO₂ partial pressure (bar), and the initial water loading divided by the saturation water loading on the sample. It returns CO₂ uptake in mol/kg. Relative humidity alone does not specify the required water fraction. The experiments introduced CO₂ after preloading the bed with water and assumed that CO₂ did not displace it.

```bash
python -m mixture_isotherms.prehydrated_13x --temperature-K 343.15 --co2-partial-pressure-bar 0.1 --initial-water-fraction 0.165
```

In Python, call `mixture_isotherms.prehydrated_13x.co2_loading(343.15, 0.1, 0.165)`. This gives 0.9711 mol/kg. The authors measured 0.97245 mol/kg at that condition.

The predictor uses equations 6 and 10–13 and the prehydrated 13X parameters in Table 3, with adsorption energy expressed in J/mol as required by the exponent in equation 10. Across the six humid isotherms in the authors’ supporting data, we obtain an RMSE of 0.0756 mol/kg for 43 positive-pressure observations. These observations contributed to the original fit. The RMSE describes residuals on this subset, rather than a prediction interval.

Experiments covered 323.15, 343.15 and 363.15 K with two prehydration levels per temperature, spanning fractions of 0.162–0.415, plus the dry material. The highest CO₂ partial pressure in any series was 0.3399 bar. Inputs within these overall limits can fall outside the measurements for an individual temperature or hydration level. The correlation assumes the authors’ 13X sample and supplies one conditional uptake, so it is separate from the binary workflow ranking.

[Article and supporting AIF files](https://doi.org/10.1021/acs.iecr.6c01757)
