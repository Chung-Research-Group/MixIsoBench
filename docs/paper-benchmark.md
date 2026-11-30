# Reproducing the paper benchmark

The paper studies CO₂/CH₄ on AFG and GIS. Its original 44 workflows cover 17 model categories. Three original RAST variants and one generalized Langmuir variant use binary calibration. The v165 archive also includes seven additional loading workflows over the same reference grid and column conditions. Use the commands below to select a comparison. [Original workflow registry](../src/mixture_isotherms/data/workflows.csv) · [Additional models and inputs](coverage-extensions.md)

## Rank models using saved scores

Supply your own copy of the paper's v162 Supplementary Data 1 ZIP as `supplementary-data-1.zip`. The benchmark does not download study data. From an installed checkout run:

```console
python -m mixture_isotherms.benchmark rank supplementary-data-1.zip --output paper_ranks.csv
python -m mixture_isotherms.benchmark rank supplementary-data-1.zip --material AFG --group pure --grid-metric mae --bed-metric mae --output pure_mae.csv
```

The default selection uses grid MAPE (%) and reports bed MAE (mol/kg). Use the second command to compare the two sets of conditions with the same metric. Both results weight the means of the two gases equally. The output includes each gas's score and eligible observation count. Lower scores rank first; exactly equal scores share a rank. Ranks describe this finite set of predictions. Scores do not estimate experimental or molecular-reference uncertainty.

The rank command also reads the companion CSV at `source/Figure_3_grid_css/grid_css_scores.csv`. The file must contain one record per material, workflow and gas, giving 176 records. Its columns are `material,workflow,component,binary_calibration,grid_n,css_n,grid_MAE_molkg,css_MAE_molkg,grid_MAPE_pct,css_MAPE_pct`. This mode validates the schema and groups and trusts the supplied score values.

## Retrieve a saved grid prediction

```console
python -m mixture_isotherms.benchmark replay supplementary-data-1.zip --material AFG --temperature 300 --pressure 1 --y-co2 0.1 --output saved_loadings.csv
```

One row per workflow gives the molecular reference and the saved predicted loading of each gas in mol/kg. The arguments denote temperature in K, ideal-gas total pressure in bar and CO₂ gas-phase mole fraction. The command accepts only stored nodes within the population-boundary mask. It labels binary-calibration states and the paper's component-specific scoring eligibility, and exposes each workflow's stored pure-input range flag. A point outside the pure-input range can still be scored if its reference is valid. An off-node request returns the available coordinates without interpolating.

## Recalculate the error statistics

```console
python -m mixture_isotherms.benchmark verify supplementary-data-1.zip
```

This command discovers the temperature planes, number of designs and axial observations per cycle step from the supplied archive, then independently scores the saved grid and bed predictions. It checks all component counts and four errors per record against the archive's score table. The population-boundary cutoff is 10⁻⁴. Binary calibration nodes are omitted from grid scores for all workflows. Only positive reference loadings enter the component scores; CO₂ additionally requires a gas-phase mole fraction of at least 0.01. The within-gas arithmetic mean weights each eligible grid point once or each eligible observation in the bed once. Repeated conditions in the bed retain their frequency. These are equilibrium loadings at step ends on the reference-model cycles.

The reader opens only the named members of the supplied archive. It checks the SHA-256 of the frozen prediction archive before opening its NPZ planes or compressed bed tables, enforces member-size limits and disables pickle. No scripts from the input ZIP are executed. Replaying and rescoring these saved quantities do not refit the models, repeat the underlying Monte Carlo calculation, or simulate alternative cycles.

The molecular reference data originate from [Yoon et al., 2025](https://doi.org/10.1021/acs.iecr.5c03794) and the [versioned study repository](https://github.com/Chung-Research-Group/reproducible-workflows/tree/313f8f4cb67ef589638b289e0fea15176d54cbdf/2025-MPD-PVSA/MPD/2-component). The saved workflow predictions and their scoring rules are those of the companion mixture-model study. The earlier molecular-data repository alone does not contain these later model predictions.
Use `python -m mixture_isotherms.benchmark rank SUPPLEMENT.zip --extended` for the expanded set of 46 loading workflows in v164. The default replays the original 44. The additional SPD route predicts adsorbed composition and has no loading rank.

For v165, `python -m mixture_isotherms.benchmark rank SUPPLEMENT.zip --include-sensitivity` combines the main cohort with the additional models that supplied predictions for both gases at every eligible grid and column condition. The archive gives separate results for each component. A direct comparison at previously saved column states tests local equilibrium predictions. New cycle simulations are required to evaluate a change in product purity, recovery or production cost.
