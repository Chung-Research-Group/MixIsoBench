# Manz–Delgass pure isotherm for IAST

`IAST_MD` and `IAST_MD2` use the general-purpose pure isotherm of Manz and Delgass as the pure input of IAST. `IAST_MD` fits one site group for each gas. `IAST_MD2` fits two site groups. [Manz and Delgass (2026), ACS Omega 11, 22171–22197](https://doi.org/10.1021/acsomega.5c13463) (CC BY 4.0) · [IAST, Myers and Prausnitz (1965)](https://doi.org/10.1002/aic.690110125)

The paper treats one adsorbing species. It gives no mixture equation. The mixture rule of the two workflows is IAST, with the solver of the other IAST workflows. The code is in `src/mixture_isotherms/manz_delgass.py`.

## Pure isotherm

One site group has five parameters: the exponent `alpha`, the constant `K1` of the first adsorption step, the constant `K2` of the later steps, the number `m` of layers after the first layer, and the capacity `N` of the first layer. With `s = (K1 x)^alpha` and `y = K2 x`, eqs 11 and 20 of the paper give

```text
Q_g = N s [B(y) + m y^m (CT - 1)] / (1 + s [G(y) + m/(m + 1) y^m (CT - 1)])

G(y)  = (1 - y^(m+1)) / (1 - y)
B(y)  = (1 - (m + 2) y^(m+1) + (m + 1) y^(m+2)) / (1 - y)^2
CT    = (1 + y + y^2 + y^3 + y^4)^(3/2)
```

At `y = 1`, `G = m + 1` and `B = (m + 1)(m + 2)/2` (eqs 21 and 22). The isotherm is the sum over the site groups (eq 42). For integer `m`, eq 20 is the site balance of eqs 4, 8, 10, 12 and 16: `m` steps with the constant `K2` and a last step with the condensation term `CT`.

The paper defines `x` as `P/P_sat` for a vapour. Section 2.1 allows `x = P` for a gas without a saturation pressure. In MixIsoBench, `x` is the fugacity in bar, `K1` and `K2` are in 1/bar, and `N` is in mol/kg. For a vapour, `K1` and `K2` then include the factor `1/P_sat`. The scale of `x` changes only `K1` and `K2` of the best fit, because the fitscore does not depend on it.

## Limits

| Condition | Result | Paper |
| --- | --- | --- |
| `m = 0` or `K2 = 0` | Sips: `N s / (1 + s)` | eq 27 |
| `m = 0` and `alpha = 1` | Langmuir: `N K1 x / (1 + K1 x)` | eq 26 |
| `x` to 0 | Sips form, with a relative difference of order `K2 x` | eqs 69 and 70 |
| `x = 0` | zero loading for all allowed parameters | section 2.7 |
| `K2 x` to infinity, `m > 0` | `(1 + m) N` | eq 23 |

The isotherm increases monotonically with `x` (Supporting Information S5.2 of the paper). IAST needs this property.

## Fit

The parameters of each gas maximize the fitscore of eqs 43 to 49:

```text
fitscore = sqrt(Lambda) / (sqrt(Lambda) + sqrt(Gamma))
Gamma    = integral of (sqrt(Q_exp) - sqrt(Q_model))^2 d(x^(1/3))
Lambda   = integral of Q_exp d(x^(1/3))
```

The trapezoid rule over the measured points, sorted by `x`, gives the two integrals. `Lambda` is a constant of the data. The fit therefore minimizes `Gamma`, a weighted sum of squares (eqs 51 to 56), with `scipy.optimize.least_squares`. A point at zero fugacity, if the data have one, is part of the trapezoid rule.

The bounds of eqs 50 and 66 to 68 have no upper limit. The solver needs finite bounds. With `x_max` the largest fugacity and `q_max` the largest loading of the data, the fit uses:

| Parameter | Bounds |
| --- | --- |
| `alpha` | 0.05 to 10 |
| `K1 x_max`, `K2 x_max` | 1e-8 to 1e8 |
| `m` | 0 to 50 |
| `N / q_max` | 1e-4 to 1e4 |

The paper also allows `m` equal to infinity, which gives the Anderson, GAB and BET limits for `K2 x < 1`. The fit does not include this case. The constraints of eq 58 on `K2` and on `N` apply only to the surface-area method of the paper, and the fit does not use them.

The fit starts from a fixed set of points: Sips starts at three exponents and three positions, and MD starts at positions of the data for `K1` and `K2`. Short runs from all starts select the best distinct results. Full runs from these give the fit. The two-group fit starts from the one-group fit: an empty second group, a Sips group added at five positions, a split of the first group, and ten pairs of steps. Group 1 is the group with the larger `K1`. The fit is therefore reproducible, and the result of `IAST_MD2` is unique in the order of the groups.

`IAST_MD` needs 5 distinct positive fugacities for each gas, and `IAST_MD2` needs 10. If the data cannot identify a parameter, for example `m` when `K2 x` stays small, the parameter stays at a value in its bounds. The isotherm is then still valid and monotone. The paper warns against an interpretation of the ten parameters of two site groups.

## Numerical method

- The code writes `G` and `B` in `ln y`. Above `y = 1` it uses `t = 1/y` and `G(y) = y^m G(t)`. The factor `y^m` and the condensation term stay as logarithms. There is no overflow for large `m` or large `K2 x`.
- Near `y = 1` (`|ln y| < 0.1`), a Taylor series in `ln y` replaces the difference of close terms. This gives the limits of eqs 21 and 22 without a special case.
- The slope `dQ/d(ln f)` is analytic. The code writes it as a sum of nonnegative terms.
- IAST needs the reduced spreading pressure `psi`, the integral of `Q` over `ln f` from zero fugacity. Below `K2 x = 1e-17` the code uses the integral of the Sips form of eq 70, `(N/alpha) ln(1 + s)`. Above it, Gauss–Legendre panels of 20 points integrate `Q`. The panel width is `2 pi / (alpha + m + 6)`, at most 1. The code keeps the integral at the ends of the panels. When a site group is within 1e-14 of `(1 + m) N`, the integral continues as a straight line.

## Checks

The tests are in `tests/test_manz_delgass.py`:

- Eq 20 against the direct sum of eqs 4, 8, 10 and 16 for integer `m`, also at `y = 1` and at large `y`.
- The limits of the table above.
- The slope against differences of eq 20 and against a 50-digit difference of eq 20 for noninteger `m`.
- `psi` against `scipy.integrate.quad`, to a relative difference of 1e-9.
- A monotone loading on a grid of `ln x` from -60 to 60, for the corners of the bounds and for random parameters in the bounds.
- The fitscore of eqs 48 and 49 for a small example.
- The fit recovers the parameters of generated data with one and with two site groups.
- With `m = 0`, IAST of the MD isotherms is IAST of the Sips isotherms with the same parameters.
- The pure limit, the order of the gases and the rejection of bad input.

## Not in the package

The paper also gives a whole-isotherm surface area (eq 57, with the constraints of eq 58) and confidence intervals from a bootstrap (section 2.6). MixIsoBench does not calculate them.
