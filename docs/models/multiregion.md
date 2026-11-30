# Multiregion extended Langmuir (MREL)

MREL predicts mixture uptake from one single-site Langmuir fit per component. The pure saturation capacities specify which regions each gas can occupy. In a binary system with capacities `Q_A ≥ Q_B`, both gases compete in a region of capacity `Q_B`, while only A can enter the remaining region of capacity `Q_A − Q_B`. A has the same affinity in both regions. With `u_i = b_i f_i`, the component loadings are

```text
q_A = Q_B u_A/(1 + u_A + u_B) + (Q_A − Q_B) u_A/(1 + u_A)
q_B = Q_B u_B/(1 + u_A + u_B)
```

Use component fugacities in bar, affinities in bar⁻¹ and absolute loadings in mol kg⁻¹. Bai and Yang used partial pressures for the gas mixtures in their examples. Their multicomponent construction orders the pure capacities and applies the competitive Langmuir equation separately to each accessible region. Equal capacities give the ordinary common-capacity extended Langmuir equation. [Bai & Yang, Eqs. 2–9 (2001)](https://doi.org/10.1006/jcis.2001.7563).

```python
from mixture_isotherms.multiregion import mrel, train

# Table 1 and Fig. 1 of Bai and Yang: ethane/methane at 293.15 K.
q = mrel([0.2044, 0.8176], capacities=[3.876, 2.588], affinities=[4.12, 0.458])

# For two measured absolute pure isotherms at the same temperature:
# predict = train("MREL", [(f_ethane, q_ethane), (f_methane, q_methane)])
# q_ethane_mix, q_methane_mix, outside_pure_range = predict([0.2044, 0.8176])
```

Here the predicted total uptake is 2.01 mol kg⁻¹ and the adsorbed ethane mole fraction is 0.782. The original figure gives about 2.0 mol kg⁻¹ and 0.78 on its MREL curves. The binary trainer fits only pure data. The low-level `mrel` function also accepts arrays of states and three or more components, with the last array axis indexing the gases.

For a comparison of the mixing rules, supply the same unconstrained unary Langmuir fits to MREL, free-capacity extended Langmuir and both size-corrected filling orders. Evaluate on the same held-out component loadings. Pure data alone supply no mixture prediction error. Use separate temperatures for temperature-specific fits and report the measured fugacity range for each gas.

## Multiregion multisite Langmuir (MR-MSL)

Here each adsorbed molecule occupies `n_i` sites. Fit the three parameters `(Q_i, K_i, n_i)` independently for each gas through the pure fractional coverage `theta_i = q_i/Q_i = K_i f_i (1−theta_i)^n_i`. The regional construction orders components by their accessible **site** inventories `n_i Q_i`. A species with a smaller molecular saturation capacity can access more sites if it has a larger footprint. For a region containing `ΔS` sites per unit mass, find the vacant fraction `v` from the first equation below, then sum each gas's regional loadings. Only gases with access to the region enter the sum. [Bai, Deng & Yang, Eqs. 1–8 (2003)](https://doi.org/10.1021/la020838v).

```text
v + sum_i K_i f_i v^n_i = 1
q_i,region = (ΔS/n_i) K_i f_i v^n_i
```

The workflow fits absolute loading at one temperature with positive capacities and affinities. It allows real-valued site counts from 1 to 20. This upper bound is a numerical fitting choice shared with the single-region multisite workflow. The lower bound represents one occupied site per molecule. A fit at the lower bound for every gas recovers MREL. Equal site inventories recover the one-region multisite model. In the package's single-region implementation the affinity parameter is `b_i = K_i/n_i`.

```python
from mixture_isotherms.multiregion import mr_msl, train

# Fig. 3 of Bai et al.: equimolar CO2/propane, H-mordenite, 303.15 K.
q = mr_msl([0.2043, 0.2043], capacities=[5.261, 1.702],
           affinities=[10.07, 84.69], footprints=[6.782, 4.591])
# The published MR-MSL curves give x_CO2 near 0.55 and total uptake near 1.98 mol/kg.

# Fit two unary isotherms at one temperature and evaluate new component fugacities.
# model = train("MR_MSL", [(f_CO2, q_CO2), (f_propane, q_propane)])
# q, outside = model.states([[0.20, 0.10], [0.30, 0.25]])
```

For a fair prediction comparison, fit both models to the same pure observations and score them on the same held-out mixtures. MR-MSL has three independently fitted parameters per gas and the constrained single-region model uses a common site inventory. A difference between those workflows can therefore include changes in the pure fits. Check the fitted footprints and the actual predicted loadings before counting agreement between MR-MSL and MREL as independent support.
