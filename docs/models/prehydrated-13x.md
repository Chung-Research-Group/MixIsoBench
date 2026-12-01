# CO₂ adsorption on prehydrated zeolite 13X

This note covers the specialist calculator `mixture_isotherms.calculators.prehydrated_13x`. It gives the CO₂ uptake on zeolite 13X with a known initial water loading. It is not a workflow in the registry.

Use this correlation when the **initial amount of adsorbed water is known**. Its inputs are the temperature (K), the CO₂ partial pressure (bar), and the initial water loading divided by the saturation water loading of the sample. It returns the CO₂ uptake in mol/kg. The relative humidity alone does not specify the necessary water fraction. The experiments added CO₂ after the bed was preloaded with water, and assumed that CO₂ did not displace the water.

```bash
python -m mixture_isotherms.calculators.prehydrated_13x --temperature-K 343.15 --co2-partial-pressure-bar 0.1 --initial-water-fraction 0.165
```

In Python, call `mixture_isotherms.calculators.prehydrated_13x.co2_loading(343.15, 0.1, 0.165)`. This gives 0.9711 mol/kg. The authors measured 0.97245 mol/kg at that condition.

The predictor uses equations 6 and 10–13 and the prehydrated 13X parameters in Table 3, with adsorption energy expressed in J/mol as required by the exponent in equation 10. For the six humid isotherms in the supporting data of the authors, the predictor gives an RMSE of 0.0756 mol/kg for 43 positive-pressure observations. These observations are part of the data of the original fit. Thus the RMSE describes the residuals on this subset. It is not a prediction interval.

The experiments covered 323.15, 343.15 and 363.15 K with two prehydration levels per temperature, with fractions of 0.162–0.415, and the dry material. The highest CO₂ partial pressure in any series was 0.3399 bar. Inputs within these overall limits can be outside the measurements for an individual temperature or hydration level. The correlation assumes the 13X sample of the authors and gives one conditional uptake. Thus it is not part of the binary workflow ranking.

[Article and supporting AIF files](https://doi.org/10.1021/acs.iecr.6c01757)
