# Predicting mixture adsorption with the Wilkins workflow

Select **67, Wilkins_selected** alongside the other mixture workflows. For each temperature with two pure isotherms, the workflow fits a pure form to each gas, pairs their sites and calculates both component loadings. A recorded decision can be used for previously assessed pure fits. [Wilkins et al.](https://doi.org/10.1021/acs.iecr.5c02627) · [SI, Figs. S3–S4](https://ndownloader.figshare.com/files/60275904#page=20)

| Available inputs | Result |
|---|---|
| Two pure isotherms | Select pure forms and calculate the mixture. Two single-site forms give one prediction. If site pairing is unresolved, the results give both loadings for each eligible assignment and their range. |
| Pure isotherms and separate binary calibration data | Of the eligible pairings, choose the one with the smallest mean absolute loading error across both gases on the same calibration points. Use separate states to evaluate that choice. |
| Pure isotherms and a recorded fit or pairing assessment | Refit the specified pure forms. A recorded accepted pairing takes precedence. An expected coadsorption behaviour supplies a provisional first choice when no binary calibration is provided. |

## Pure fits

Wilkins starts with single-site Langmuir for type I, and single-site BET, GAB or anti-Langmuir for type II or III. If the single-site model fits poorly, Fig. S3 points to dual-site Langmuir or dual-site BET, respectively. An assessment that both fits fail leaves the workflow unresolved.

For unattended runs, MixIsoBench compares SSL, DSL, BET, anti-Langmuir and DSBET. At one temperature GAB can be represented by the same functional form as BET. The automatic criterion is the lowest corrected Akaike information criterion (AICc) for the absolute loading residuals of each pure gas. This is a package choice. The original decision tree lets the investigator assess the fit. The criterion assumes independent residuals of equal variance within each gas. It selects among the fitted forms and does not establish an adsorption mechanism. [Small-sample AIC](https://doi.org/10.1093/biomet/76.2.297)

All candidates use the same positive-pressure observations. With `n` observations and `k` fitted quantities including residual variance, candidates require `n > k + 1`. The program uses `n log(RSS/n) + 2k + 2k(k+1)/(n-k-1)`. Uptakes are scaled by their measured maximum and the mean squared residual is bounded below by `1e-20` to handle exact numerical fits. This bound has no experimental interpretation.

## Site pairing

| Pure fits | Eligible assignments | First trial for near-ideal coadsorption | First trial for nonideal coadsorption |
|---|---|---|---|
| Single / single | One assignment | Single-site | Single-site |
| Dual / dual | Perfect-positive (PP), perfect-negative (PN) | PP | PN |
| Single / dual | PP, PN, equal-energy sites (EES) | PP | EES |

The stronger site is identified by the difference between first-layer and upper-layer affinities. For two dual-site gases PP pairs the higher-ranked terms and PN pairs opposite terms. For a single/dual pair, the single-site gas competes on the stronger site in PP, the weaker site in PN, or both sites in EES. The single/dual implementation follows the F-200 procedure in Tables 7–8: fit the single-site gas first, then refit the dual-site gas with the same total capacity. All three pairings use these fixed pure curves. Inspect the constrained fit if that shared capacity is questionable for another system. In EES both site types retain the first- and upper-layer affinities of the single-site gas.

With calibration, each candidate must give finite loadings at all calibration states. A numerical tie is reported with its alternatives. When several assignments remain, `wilkins_candidates` contains the two component loadings for each one. The reported limits are the extrema across candidates, with no statistical confidence level. Evaluation and calibration files are checked for overlapping temperature, pressure and composition. For a manually entered observation the program records the pairing as observation-informed. It cannot identify the measurements the operator consulted. Use separate observations to evaluate that choice; scores against observations used to select a pairing describe agreement on the selection data. The adaptive workflow can appear in prediction-error comparisons and contributes no additional vote to the DSBET model family in the consensus.

## Running the F-200 example

From the repository root:

```sh
mixisobench predict --workflow 67 --pure-1 examples/special/wilkins_f200/pure_CO2.csv --pure-2 examples/special/wilkins_f200/pure_H2O.csv --states examples/special/wilkins_f200/states.csv --output predictions.csv
```

This gives PP, PN and EES from the [published pure fits](../../examples/special/wilkins_f200/README.md). Add `--wilkins-decision examples/special/wilkins_f200/guide_inputs.json` to use the authors' nonideal-coadsorption observation. At 303.15 K and 45.1% relative humidity the resulting EES trial predicts 0.418 mol/kg CO₂ and 9.12 mol/kg water. A downloaded browser decision works with the same flag at a single temperature. For several temperatures, use a [material- and temperature-specific decision file](../../examples/special/wilkins_f200/model_inputs.json) with `--model-inputs`. Each entry overrides the assessment at its specified temperature. At other temperatures with both pure isotherms, MixIsoBench fits the pure models independently using AICc. The output records the pure forms, pairing and basis for each choice.
