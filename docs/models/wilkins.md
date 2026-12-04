# Wilkins workflow

This note covers workflow 67, `Wilkins_selected`. Select it together with the other mixture workflows. For each temperature with two pure-component isotherms, the workflow fits a pure form to each gas, pairs their sites and calculates the two component loadings. A recorded decision can be used for previously assessed pure-component fits. [Wilkins et al.](https://doi.org/10.1021/acs.iecr.5c02627) · [SI, Figs. S3–S4](https://ndownloader.figshare.com/files/60275904#page=20)

## Equations

### Pure-component fits

Wilkins starts with single-site Langmuir for type I, and with single-site BET, GAB or anti-Langmuir for type II or III. If the single-site model fits poorly, Fig. S3 points to dual-site Langmuir or dual-site BET, respectively. An assessment that both fits fail leaves the workflow unresolved.

For unattended runs, MixIsoBench compares SSL, DSL, BET, anti-Langmuir and DSBET. At one temperature, GAB has the same functional form as BET. The automatic criterion is the lowest corrected Akaike information criterion (AICc) for the absolute loading residuals of each pure gas. [Small-sample AIC](https://doi.org/10.1093/biomet/76.2.297)

All candidates use the same positive-pressure observations. With `n` observations and `k` fitted quantities including the residual variance, the candidates need `n > k + 1`. The program uses `n log(RSS/n) + 2k + 2k(k+1)/(n-k-1)`. The uptakes are scaled by their measured maximum. The mean squared residual has a lower bound of `1e-20`, for exact numerical fits. This bound has no experimental meaning.

### Site pairing

| Pure-component fits | Eligible assignments | First trial for near-ideal coadsorption | First trial for nonideal coadsorption |
|---|---|---|---|
| Single / single | One assignment | Single-site | Single-site |
| Dual / dual | Perfect-positive (PP), perfect-negative (PN) | PP | PN |
| Single / dual | PP, PN, equal-energy sites (EES) | PP | EES |

The difference between the first-layer and upper-layer affinities identifies the stronger site. For two dual-site gases, PP pairs the higher-ranked terms and PN pairs opposite terms. For a single/dual pair, the single-site gas competes on the stronger site in PP, on the weaker site in PN, or on both sites in EES. In EES both site types keep the first- and upper-layer affinities of the single-site gas.

The single/dual implementation follows the F-200 procedure in Tables 7–8. It fits the single-site gas first. Then it fits the dual-site gas again with the same total capacity. All three pairings use these fixed pure-component curves.

## Inputs

| Available inputs | Result |
|---|---|
| Two pure-component isotherms | Select pure-component isotherm equations and calculate the mixture. Two single-site forms give one prediction. If site pairing is unresolved, the results give both loadings for each eligible assignment and their range. |
| Pure-component isotherms and separate binary calibration data | Of the eligible pairings, choose the one with the smallest mean absolute loading error across both gases on the same calibration points. Use separate data points to evaluate that choice. |
| Pure-component isotherms and a recorded fit or pairing assessment | Refit the specified pure-component isotherm equations. A recorded accepted pairing takes precedence. An expected coadsorption behaviour supplies a provisional first choice when no binary calibration is provided. |

With calibration, each candidate must give finite loadings at all calibration data points. The program checks the evaluation and calibration files for overlap in temperature, pressure and composition. A numerical tie is reported with its alternatives. When several assignments remain, `wilkins_candidates` contains the two component loadings for each one. The reported limits are the extrema across the candidates, with no statistical confidence level.

## Checks against the source: the F-200 example

From the repository root:

```sh
mixisobench predict --workflow 67 --pure-1 examples/special/wilkins_f200/pure_CO2.csv --pure-2 examples/special/wilkins_f200/pure_H2O.csv --states examples/special/wilkins_f200/states.csv --output predictions.csv
```

This gives PP, PN and EES from the [published pure-component fits](../../examples/special/wilkins_f200/README.md). Add `--wilkins-decision examples/special/wilkins_f200/guide_inputs.json` to use the authors' nonideal-coadsorption observation. At 303.15 K and 45.1% relative humidity the resulting EES trial predicts 0.418 mol/kg CO₂ and 9.12 mol/kg water. A downloaded browser decision works with the same flag at a single temperature. For several temperatures, use a [material- and temperature-specific decision file](../../examples/special/wilkins_f200/model_inputs.json) with `--model-inputs`. Each entry overrides the assessment at its specified temperature. At other temperatures with both pure-component isotherms, MixIsoBench fits the pure-component models independently using AICc. The output records the pure-component isotherm equations, pairing and basis for each choice.

## Limits

- The AICc criterion is a choice of the package. The original decision tree lets the investigator assess the fit. The criterion assumes independent residuals of equal variance within each gas. It selects among the fitted forms and does not establish an adsorption mechanism.
- If the shared capacity of the single/dual procedure is questionable for another system, inspect the constrained fit.
- For a manually entered observation, the program records the pairing as observation-informed. It cannot identify the measurements that the operator consulted. Use separate observations to evaluate that choice. Errors at the observations that selected a pairing describe the agreement on the selection data only.
- The adaptive workflow can appear in prediction-error comparisons. It adds no weight to the DSBET models in the consensus.
