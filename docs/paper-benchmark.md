# Reproducing the paper benchmark

The CO₂/CH₄ study compares 51 workflows for AFG and GIS at the same equilibrium grid and column conditions. The tabulated IAST control has its own pure-fugacity coverage. Talu SPD predicts adsorbed composition, and the shared site capacity required by CAMT was unavailable. [Model catalogue](workflows.md)

Supply the manuscript’s Supplementary Data 1 ZIP. The following command compares all 51 for an archive from v165 or later.

```sh
python -m mixture_isotherms.benchmark rank supplementary-data-1.zip --include-sensitivity --output paper_ranks.csv
```

The grid selection uses mean absolute percentage error. The bed comparison uses mean absolute error in mol/kg. Both give the two component means equal weight. Earlier archive comparisons remain available with the default rank command (44 workflows) and `--extended` (46 workflows).

| Task | Command |
| --- | --- |
| Retrieve saved equilibrium loadings at a stored grid point | `python -m mixture_isotherms.benchmark replay supplementary-data-1.zip --material AFG --temperature 300 --pressure 1 --y-co2 0.1 --output saved_loadings.csv` |
| Recalculate the archived primary scores from saved predictions | `python -m mixture_isotherms.benchmark verify supplementary-data-1.zip` |

The archive reader checks population support, component eligibility and calibration exclusions. Bed scores describe equilibrium at step ends in the reference cycles. Predicting changes in purity, recovery or cost requires running new cycles. [Molecular reference study](https://doi.org/10.1021/acs.iecr.5c03794) · [Versioned reference data](https://github.com/Chung-Research-Group/reproducible-workflows/tree/313f8f4cb67ef589638b289e0fea15176d54cbdf/2025-MPD-PVSA/MPD/2-component)
