# Paper benchmark

This guide shows how to rank, replay and verify the saved CO₂/CH₄ benchmark from its Supplementary Data 1 archive.

Supply the v173 Supplementary Data 1 ZIP of the CO₂/CH₄ study. The command below reads the component scores, checks their eligibility counts and ranks the workflows with the selected grid and bed metrics. The v173 archive has grid and bed scores for 53 workflows.

```sh
python -m mixture_isotherms.core.benchmark rank supplementary-data-1.zip --include-activity --output paper_ranks.csv
```

The grid selection uses mean absolute percentage error. The bed comparison uses mean absolute error in mol/kg. Both give the two component means equal weight. The earlier archive comparisons are also available: the default rank command (44 workflows), `--extended` (46) and `--include-sensitivity` (51).

| Task | Command |
| --- | --- |
| Retrieve saved equilibrium loadings at a stored grid point | `python -m mixture_isotherms.core.benchmark replay supplementary-data-1.zip --material AFG --temperature 300 --pressure 1 --y-co2 0.1 --output saved_loadings.csv` |
| Recalculate the archived primary scores from saved predictions | `python -m mixture_isotherms.core.benchmark verify supplementary-data-1.zip` |

The archive reader checks the population support, the component eligibility and the calibration exclusions. The bed scores describe the equilibrium at the step ends of the reference cycles. A prediction of changes in purity, recovery or cost needs new cycle calculations. [Molecular reference study](https://doi.org/10.1021/acs.iecr.5c03794) · [Versioned reference data](https://github.com/Chung-Research-Group/reproducible-workflows/tree/313f8f4cb67ef589638b289e0fea15176d54cbdf/2025-MPD-PVSA/MPD/2-component)
