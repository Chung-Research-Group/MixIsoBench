# Heterogeneous sites and zeolite cages

These two routes evaluate absolute loadings at one temperature. They require structural inputs in addition to the two unary isotherms. The predictor fits one reference affinity per component from the unary measurements. Component order in every array follows the two input files.

## Nitta heterogeneous multisite occupancy

[Nitta, Kuro-Oka & Katayama (1984)](https://doi.org/10.1252/jcej.17.45) allow a molecule to occupy several site types with different affinities for its functional groups. `Nitta_heterogeneous` implements their Eqs. 14, 17 and 29 without lateral interactions. At a given temperature, the required parameters are:

| Field | Meaning |
|---|---|
| `site_capacity_mol_kg` | Total mol of accessible elementary sites per kg adsorbent. |
| `site_fractions` | Positive number fractions of the site types, in order, summing to one. |
| `occupancies` | Two rows in component order. Each entry gives the effective number of elementary sites occupied by that component's specified group (Eq. 24), including its multiplicity. A group shared by both molecules occupies one column. |
| `energy_offsets_K` | One row per site type and one column per group. Each offset is the increase in binding energy over the first site type, divided by Boltzmann's constant (kelvin). The first row is zero. A positive value makes that site type more attractive. |

The paper's 5A example (Table 2) at −200 °F has 7.84 mol sites/kg and site fractions 0.67 and 0.33. O₂ and N₂ each use one distinct group, with occupancies 1.375 and 1.624. The reported 5A CO energy contrast, when CO is used, was estimated by transfer from 10X. Measured site populations and an independently supported group assignment are important: many assignments can be consistent with two pure curves. See the [5A input example](../../examples/special/zeolite_models/nitta_5a.json).

For implementation, let `v_s` be the fraction of each site type left vacant, `r_sg` its Boltzmann factor relative to the reference site, and `u_g = sum_s f_s r_sg v_s`. Component density in molecules per elementary site is `d_i = K_i p_i product_g u_g^(n_ig)`. The global coverage of group g is `c_g = sum_i n_ig d_i`. The simultaneous balance `1/v_s = 1 + sum_g c_g r_sg/u_g` gives the site vacancies. Multiplying `d_i` by the site capacity gives the loading. A single site type recovers the homogeneous noninteracting multisite form; unit occupancy with one group per molecule recovers competitive Langmuir adsorption on each site type. Tests compare the three binary pairs in each of the authors' Figs. 5 and 6 with the published model curves at a gas mole fraction of 0.5.

## Ruthven cage free-volume model

[Ruthven, Loughlin & Holborow (1973)](https://doi.org/10.1016/0009-2509(77)80004-3) described equilibrium in an ensemble of independent cavities. `Ruthven_cage` uses the original convention reproduced in Eq. 3.102 of Ruthven's *Principles of Adsorption and Adsorption Processes* (1984, p. 80). Measured per-cage Henry constants include the confinement of the first molecule. The free-volume penalty is applied when two or more molecules occupy a cage. The authors subsequently tested this treatment for O₂, N₂, CO and CH₄ on 5A. [Ruthven (1976)](https://doi.org/10.1002/aic.690220419)

| Field | Meaning |
|---|---|
| `cage_density_mol_kg` | Mol of accessible cages per kg on the same adsorbent mass basis as the unary loadings. |
| `molecular_volume_fractions` | Two effective molecular volumes divided by accessible cage volume, in component order. Both ratios lie strictly between zero and one. They may come from an independent characterization or prior unary fit. |

For a pair of occupation numbers `(a,b)`, the unnormalized population is `(K1 p1)^a (K2 p2)^b / (a! b!)`, multiplied by `(1 - a v1/V - b v2/V)^(a+b)` when at least two molecules are present. Configurations with no free volume have zero weight, and the empty cage has unit weight. The normalized mean count of each component is converted to mol/kg using the cage density. With equal volume fractions, composition depends only on the two Henry activities and agrees with IAST for these model unary curves. The [5A example](../../examples/special/zeolite_models/ruthven_5a.json) uses the 145 K CO and N₂ ratios in Ruthven's Table 4.1. The test also checks the total and component ratio in the published CO/N₂ model curve (Fig. 4.17a) within graphical precision.

## Fitting and use

Provide the temperature-specific parameters in the `--model-inputs` JSON file with the same material and component names used in the pure data. Supply pure data for each gas at the selected temperature. For example:

```sh
mixisobench predict --pure-1 O2.csv --pure-2 N2.csv --states states.csv --workflow Nitta_heterogeneous --model-inputs examples/special/zeolite_models/nitta_5a.json --output mixture.csv
```

For both routes the fitter inverts each positive unary loading using the supplied geometry. It then fits the additive intercept `ln K_i` in `ln(activity) = ln K_i + ln(f_i)`, giving equal weight to squared log-fugacity residuals. This specifies the numerical regression used here; it does not imply that the original papers used these weights. Nonzero calibration pressures require a positive loading below the model's structural saturation. A pure zero-pressure origin can also be supplied. The original gas-pressure treatments use ideal gas pressures in bar; MixIsoBench accepts the user's partial fugacities as its activities in bar. A model evaluated outside a measured positive partial-fugacity range carries the standard range flag.
