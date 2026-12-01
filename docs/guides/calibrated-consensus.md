# Calibrated consensus

The consensus of the workbench uses the pure isotherms only. This guide gives the equations of the calibrated consensus, which also uses a small number of measured binary states, and the check on the measured CALF-20 example. It also gives the reason why the pure-fit NRMSE limit of the screen is off by default.

## Equations

The calibrated consensus uses the admitted workflows at one temperature and the measured binary states at that temperature. For workflow w, gas i and measured state k:

$$r_{i,w,k} = \ln\frac{q_{i,w}(P_k, y_k)}{q_{i,k}^{\mathrm{meas}}}$$

$$\omega_w = \frac{1}{Z}\,\frac{1}{n_{F(w)}}\exp\left[-\frac{1}{2}\sum_i\sum_k\left(\frac{r_{i,w,k}}{s_i}\right)^2\right]$$

$$Q^*_i(P, y) = \exp\left[\sum_w \omega_w \ln q_{i,w}(P, y)\right]$$

- $s_i$ is the relative uncertainty of the measured loadings of gas i. The default is 10% for each gas. Set it to the uncertainty of your measurement.
- $n_{F(w)}$ is the number of admitted workflows in the model form of w. Each form thus has the same prior weight, and its workflows share it. A form with many variants does not get more weight, and the binary states can still select one variant of a form.
- $Z$ makes the sum of the weights equal to 1.
- A workflow without a value at a measured state that has a reference loading gets no weight.
- The band of the calibrated surface is the weighted 16th to 84th percentile of the workflow loadings.
- The calibrated selectivity is $S^* = \exp\left[\sum_w \omega_w \ln S_w\right]$, with $S_w = (q_{1,w}/q_{2,w})/(y_1/y_2)$ of each workflow. Its band is the weighted 16th to 84th percentile of $\ln S_w$. The error at a left-out state is also given for the selectivity.
- The effective number of workflows is $1/\sum_w \omega_w^2$.
- The error at a left-out state: each measured state in turn is left out, and the weights from the other states predict it. The value is the mean absolute percentage error of these predictions.

The code is `Session._calibrate` in `src/mixture_isotherms/web.py`.

## The pure-fit limit is off by default

The screen admits a workflow if its calculation fails at no grid state and its response matrix has no negative eigenvalue. The pure-fit NRMSE limit, max(2 × best NRMSE, 1%), is an option. The CALF-20 example ([data](../../examples/calf20_co2_n2/README.md)) gave these results for the admitted workflows that predict all seven binary states:

| | 25 °C fits, 73 workflows | Heat fit at 22 °C, 74 workflows |
| --- | --- | --- |
| Spearman rank correlation, pure-fit NRMSE and N2 error | 0.16 | 0.03 |
| Spearman rank correlation, pure-fit NRMSE and CO2 error | 0.53 | 0.75 |

With the limit on at 25 °C, 8 of the 73 workflows pass. The nine workflows with the smallest N2 error (5.8% to 9.9%) have a pure-fit NRMSE of 1.02% to 1.85% and are excluded. Thus a small pure-fit error does not identify a workflow that predicts the weakly adsorbed gas well. The N2 isotherm is almost linear in the measured range, and the N2 loading in the mixture depends on how a workflow shares the sites between the gases. The pure isotherms do not give this information.

## Check on CALF-20

The seven binary states are at 0.97 bar from one breakthrough experiment at 22 °C. The 25 °C fits use the nearest pure isotherms; the heat fit evaluates the workflows at 295.15 K. The uncertainties are 3% for CO2 and 10% for N2, from the comparison in the data README. For one or two states, the table gives the median (minimum to maximum) of the mean absolute percentage error at the other states, over all choices of the states (7 and 21 choices).

| Fit | Binary states used | CO2 error (%) | N2 error (%) |
| --- | --- | --- | --- |
| 25 °C | none (consensus) | 1.98 | 46.7 |
| 25 °C | 1 | 1.47 (1.22 to 1.82) | 7.6 (5.1 to 8.5) |
| 25 °C | 2 | 1.52 (0.77 to 1.96) | 7.0 (4.7 to 11.4) |
| 25 °C | 7, error at a left-out state | 1.35 | 6.2 |
| Heat fit, 22 °C | none (consensus) | 2.53 | 55.5 |
| Heat fit, 22 °C | 1 | 1.85 (1.61 to 2.23) | 6.5 (6.2 to 25.6) |
| Heat fit, 22 °C | 2 | 1.95 (1.25 to 2.67) | 7.1 (3.1 to 9.5) |
| Heat fit, 22 °C | 7, error at a left-out state | 1.96 | 6.5 |

The selectivity (x1/x2)/(y1/y2) at the same states, with the 25 °C fits and the same uncertainties:

| Prediction | Selectivity error (%) |
| --- | --- |
| Consensus, no binary state | 100 |
| `IAST_DSL`, no binary state | 92.6 |
| Calibrated, 1 state | 7.3 (4.9 to 8.5) |
| Calibrated, 2 states | 6.2 (3.7 to 10.9) |
| Calibrated, 7 states, error at a left-out state | 5.8 |

The measured selectivity falls from 162 at y1 = 0.05 to 25.9 at y1 = 0.8. The consensus band contains the measured value at all seven states, but its width (84th divided by 16th percentile) increases from 2.0 at y1 = 0.05 to 18.8 at y1 = 0.8. Thus without binary states the band shows how much the choice of model changes the selectivity, and the consensus selectivity is not more accurate than IAST. The admitted IAST workflows use the IAST mixing rule, or an explicit approximation of it, with different pure isotherms. The 17 of them that give a value at y1 = 0.5 give N2 loadings from 1e-7 to 0.037 mol/kg; the measured value is 0.060 mol/kg. `IAST_tabulated` gives no value at these states.

With 10% for both gases at 25 °C, one state gives an N2 error of 6.9% (5.2 to 11.0). With all seven states, the largest weights at 25 °C go to `SIAST_DSL_aligned` and `SIAST_DSL_crossed` (0.29 each), `HIAS_binomial` (0.23) and `MR_MSL` (0.11). The effective number of workflows is 4.3.

## Limits of the check

- There is one adsorbent and one gas pair.
- The seven states have one pressure and come from one experiment. Their errors are correlated, so the error at a left-out state is optimistic for other pressures and temperatures. Measure binary states at the conditions that you will use.
- The N2 loadings have an uncertainty of approximately 10%. Differences smaller than this are not significant.
- The 25 °C fits are compared with data at 22 °C. The data README gives the size of this difference.
