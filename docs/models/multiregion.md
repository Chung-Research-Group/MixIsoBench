# Multiregion Langmuir models

This note covers two workflows: `MREL` (multiregion extended Langmuir) and `MR_MSL` (multiregion multisite Langmuir). Both fit the pure-component isotherms of each gas independently. The pure saturation capacities, or site inventories, then specify which regions each gas can occupy.

## Equations

### Multiregion extended Langmuir (MREL)

MREL predicts the mixture uptake from one single-site Langmuir fit per component. In a binary system with capacities `Q_A ≥ Q_B`, both gases compete in a region of capacity `Q_B`. Only A can enter the remaining region of capacity `Q_A − Q_B`. A has the same affinity in the two regions. With `u_i = b_i f_i`, the component loadings are

```text
q_A = Q_B u_A/(1 + u_A + u_B) + (Q_A − Q_B) u_A/(1 + u_A)
q_B = Q_B u_B/(1 + u_A + u_B)
```

The multicomponent construction of Bai and Yang orders the pure capacities and applies the competitive Langmuir equation separately to each accessible region. Equal capacities give the ordinary common-capacity extended Langmuir equation. [Bai & Yang, Eqs. 2–9 (2001)](https://doi.org/10.1006/jcis.2001.7563)

### Multiregion multisite Langmuir (MR-MSL)

Here each adsorbed molecule occupies `n_i` sites. The pure fractional coverage is `theta_i = q_i/Q_i = K_i f_i (1−theta_i)^n_i`. The regional construction orders the components by their accessible **site** inventories `n_i Q_i`. A species with a smaller molecular saturation capacity can have access to more sites if it has a larger molecular area. For a region with `ΔS` sites per unit mass, find the vacant fraction `v` from the first equation below. Then add the regional loadings of each gas. Only the gases that have access to the region enter the sum. [Bai, Deng & Yang, Eqs. 1–8 (2003)](https://doi.org/10.1021/la020838v)

```text
v + sum_i K_i f_i v^n_i = 1
q_i,region = (ΔS/n_i) K_i f_i v^n_i
```

A fit at the lower bound of `n_i` for every gas gives MREL. Equal site inventories give the one-region multisite model. In the single-region implementation of the package, the affinity parameter is `b_i = K_i/n_i`.

## Inputs

Use component fugacities in bar, affinities in bar⁻¹ and absolute loadings in mol kg⁻¹. Bai and Yang used partial pressures for the gas mixtures in their examples.

- `MREL`: the binary trainer fits only the pure-component data. The low-level `mrel` function also accepts arrays of states and three or more components. The last array axis is the gas index.
- `MR_MSL`: fit the three parameters `(Q_i, K_i, n_i)` independently for each gas. The workflow fits the absolute loading at one temperature with positive capacities and affinities. It allows real-valued site counts from 1 to 20. The upper bound is a numerical fitting choice, the same as for the single-region multisite workflow. The lower bound is one occupied site per molecule.

## Checks against the source

```python
from mixture_isotherms.langmuir.multiregion import mrel, train

# Table 1 and Fig. 1 of Bai and Yang: ethane/methane at 293.15 K.
q = mrel([0.2044, 0.8176], capacities=[3.876, 2.588], affinities=[4.12, 0.458])

# For two measured absolute pure-component isotherms at the same temperature:
# predict = train("MREL", [(f_ethane, q_ethane), (f_methane, q_methane)])
# q_ethane_mix, q_methane_mix, outside_pure_range = predict([0.2044, 0.8176])
```

Here the predicted total uptake is 2.01 mol kg⁻¹ and the adsorbed ethane mole fraction is 0.782. The MREL curves of the original figure give approximately 2.0 mol kg⁻¹ and 0.78.

```python
from mixture_isotherms.langmuir.multiregion import mr_msl, train

# Fig. 3 of Bai et al.: equimolar CO2/propane, H-mordenite, 303.15 K.
q = mr_msl([0.2043, 0.2043], capacities=[5.261, 1.702],
           affinities=[10.07, 84.69], footprints=[6.782, 4.591])
# The published MR-MSL curves give x_CO2 near 0.55 and total uptake near 1.98 mol/kg.

# Fit two unary isotherms at one temperature and evaluate new component fugacities.
# model = train("MR_MSL", [(f_CO2, q_CO2), (f_propane, q_propane)])
# q, outside = model.states([[0.20, 0.10], [0.30, 0.25]])
```

## Limits

- Pure-component data alone give no mixture prediction error. To compare the mixing rules, supply the same unconstrained unary Langmuir fits to MREL, to free-capacity extended Langmuir and to the two size-corrected filling orders. Evaluate them on the same held-out component loadings. Use separate temperatures for temperature-specific fits, and report the measured fugacity range of each gas.
- MR-MSL has three independently fitted parameters per gas. The constrained single-region model uses a common site inventory. Thus a difference between those workflows can include changes in the pure-component fits. For a fair comparison, fit the two models to the same pure observations and score them on the same held-out mixtures.
- Check the fitted footprints and the predicted loadings before you count agreement between MR-MSL and MREL as independent support.
