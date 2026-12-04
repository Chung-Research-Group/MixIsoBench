# Calibrated consensus

This guide gives the equations of the calibrated consensus, the check on the measured CALF-20 example, and the reason why the NRMSE of the pure-component fit limit of screening is off by default.

The consensus uses the pure-component isotherms only. The calibrated consensus also uses a small number of measured binary data points.

## Equations

The calibrated consensus uses the retained workflows at one temperature and the measured binary data points at that temperature. For workflow w, gas i and measured data point k:

$$r_{i,w,k} = \ln\frac{q_{i,w}(P_k, y_k)}{q_{i,k}^{\mathrm{meas}}}$$

$$\omega_w = \frac{1}{Z}\,\frac{1}{n_{F(w)}}\exp\left[-\frac{1}{2}\sum_i\sum_k\left(\frac{r_{i,w,k}}{s_i}\right)^2\right]$$

$$Q^*_i(P, y) = \exp\left[\sum_w \omega_w \ln q_{i,w}(P, y)\right]$$

- $s_i$ is the relative uncertainty of the measured loadings of gas i. The default is 10% for each gas. Set it to the uncertainty of your measurement.
- $n_{F(w)}$ is the number of retained workflows in the model of w. Each form thus has the same prior weight, and its workflows share it. A form with many variants does not get more weight, and the binary data points can still select one variant of a form.
- $Z$ makes the sum of the weights equal to 1.
- A workflow without a value at a measured data point that has a reference loading gets no weight.
- The band of the calibrated surface is the weighted 16th to 84th percentiles of the workflow loadings.
- The calibrated selectivity is $S^* = \exp\left[\sum_w \omega_w \ln S_w\right]$, with $S_w = (q_{1,w}/q_{2,w})/(y_1/y_2)$ of each workflow. Its band is the weighted 16th to 84th percentiles of $\ln S_w$. The error at held-out data points is also given for the selectivity.
- The effective number of workflows is $1/\sum_w \omega_w^2$.
- The error at held-out data points: each measured data point in turn is held out, and the weights from the other data points predict it. The value is the mean absolute percentage error of these predictions. The workbench shows it as **Error at a held-out data point**.

The code is `Session._calibrate` in `src/mixture_isotherms/web.py`.

## The NRMSE of the pure-component fit limit is off by default

The stability test retains a workflow if its calculation fails at no grid point, it gives a value at one grid point or more, and the symmetric part of its Jacobian matrix has no negative eigenvalue. The NRMSE of the pure-component fit limit, max(2 × best NRMSE, 1%), is an option. The CALF-20 example ([data](../../examples/calf20_co2_n2/README.md)) gave these results for the retained workflows that predict all seven binary data points:

| | 25 °C fits, 76 workflows | Heat fit at 22 °C, 77 workflows |
| --- | --- | --- |
| Spearman rank correlation, NRMSE of the pure-component fit and N2 error | 0.15 | 0.01 |
| Spearman rank correlation, NRMSE of the pure-component fit and CO2 error | 0.53 | 0.75 |

The runs use the 89 workflows of the default selection and the grid of the CALF-20 run in [thermodynamic consistency](thermodynamic-consistency.md#6-results-on-three-data-sets): 17 pressures from 0.485 to 0.97 bar, and 15 compositions from 0.05 to 0.95 with the seven compositions of the binary data points. The errors are mean absolute percentage errors at the binary data points. The NRMSE of the pure-component fit is the mean of the two gases.

With the limit on at 25 °C, 8 of the 76 workflows pass. The nine workflows with the smallest N2 error (5.8% to 9.9%) have a NRMSE of the pure-component fit of 1.02% to 1.85% and are excluded. Thus a small pure-component fit error does not identify a workflow that predicts the weakly adsorbed gas well. The N2 isotherm is almost linear in the measured range, and the N2 loading in the mixture depends on how a workflow shares the sites between the gases. The pure-component isotherms do not give this information.

## Check on CALF-20

The seven binary data points are at 0.97 bar from one breakthrough experiment at 22 °C. The 25 °C fits use the nearest pure-component isotherms. The heat fit evaluates the workflows at 295.15 K. The uncertainties are 3% for CO2 and 10% for N2, from the comparison in the data README. For one or two data points, the table gives the median (minimum to maximum) of the mean absolute percentage error at the validation data points, over all choices of these data points (7 and 21 choices). For 7 data points, each data point in turn is left out and predicted with the weights from the other six.

| Fit | Binary data points used | CO2 error (%) | N2 error (%) |
| --- | --- | --- | --- |
| 25 °C | none (consensus) | 1.94 | 44.4 |
| 25 °C | 1 | 1.50 (1.21 to 1.81) | 7.2 (5.2 to 8.1) |
| 25 °C | 2 | 1.49 (0.78 to 1.96) | 6.7 (4.4 to 10.1) |
| 25 °C | 7, each held out in turn | 1.35 | 6.3 |
| Heat fit, 22 °C | none (consensus) | 2.69 | 53.0 |
| Heat fit, 22 °C | 1 | 1.88 (1.65 to 2.22) | 6.4 (5.9 to 26.2) |
| Heat fit, 22 °C | 2 | 1.91 (1.28 to 2.65) | 7.0 (3.2 to 9.3) |
| Heat fit, 22 °C | 7, each held out in turn | 1.91 | 6.3 |

The selectivity (x1/x2)/(y1/y2) at the same data points, with the 25 °C fits and the same uncertainties:

| Prediction | Selectivity error (%) |
| --- | --- |
| Consensus, no binary data point | 93.3 |
| `IAST_DSL`, no binary data point | 92.6 |
| Calibrated, 1 data point | 6.8 (5.0 to 8.0) |
| Calibrated, 2 data points | 6.2 (3.6 to 9.7) |
| Calibrated, 7 data points, each held out in turn | 5.9 |

The measured selectivity falls from 162 at y1 = 0.05 to 25.9 at y1 = 0.8. The consensus band contains the measured value at all seven data points, but its width (84th divided by 16th percentile) increases from 2.0 at y1 = 0.05 to 18.2 at y1 = 0.8. Thus without binary data points the band shows how much the choice of model changes the selectivity, and the consensus selectivity is not more accurate than IAST. The retained IAST workflows use the IAST mixing rule, or an explicit approximation of it, with different pure-component isotherms. At y1 = 0.5 the 18 retained IAST workflows give N2 loadings from 5e-8 to 0.036 mol/kg. The measured value is 0.060 mol/kg.

With 10% for both gases at 25 °C, one data point gives an N2 error of 7.0% (5.4 to 9.9). With all seven data points, the largest weights at 25 °C go to `HIAS_binomial` (0.29), `MR_MSL` (0.24), and `SIAST_DSL_aligned` and `SIAST_DSL_crossed` (0.21 each). The effective number of workflows is 4.3.

## Limits of the check

- There is one adsorbent and one gas pair.
- The seven data points have one pressure and come from one experiment. Their errors are correlated, so the error at held-out data points is optimistic for other pressures and temperatures. Measure binary data points at the conditions that you will use.
- The N2 loadings have an uncertainty of approximately 10%. Differences smaller than this are not significant.
- The 25 °C fits are compared with data at 22 °C. The data README gives the size of this difference.
