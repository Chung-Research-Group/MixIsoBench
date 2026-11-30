# Reproducing the paper benchmark

The CO₂/CH₄ study compares all 60 workflows over the same operating grid and column conditions. Some models require additional physical inputs. For instance, gBET requires a dew state and the Talu SPD workflow predicts adsorbed composition on one calibrated isobar. [Model catalogue](workflows.md)

Supply the manuscript’s v173 Supplementary Data 1 ZIP. This command reads the component scores, checks their eligibility counts and ranks the workflows using your selected grid and bed metrics. The v173 archive has grid and bed scores for 53 workflows.

```sh
python -m mixture_isotherms.benchmark rank supplementary-data-1.zip --include-activity --output paper_ranks.csv
```

The grid selection uses mean absolute percentage error. The bed comparison uses mean absolute error in mol/kg. Both give the two component means equal weight. Earlier archive comparisons remain available with the default rank command (44 workflows), `--extended` (46) and `--include-sensitivity` (51).

| Task | Command |
| --- | --- |
| Retrieve saved equilibrium loadings at a stored grid point | `python -m mixture_isotherms.benchmark replay supplementary-data-1.zip --material AFG --temperature 300 --pressure 1 --y-co2 0.1 --output saved_loadings.csv` |
| Recalculate the archived primary scores from saved predictions | `python -m mixture_isotherms.benchmark verify supplementary-data-1.zip` |

The archive reader checks population support, component eligibility and calibration exclusions. Bed scores describe equilibrium at step ends in the reference cycles. Predicting changes in purity, recovery or cost requires running new cycles. [Molecular reference study](https://doi.org/10.1021/acs.iecr.5c03794) · [Versioned reference data](https://github.com/Chung-Research-Group/reproducible-workflows/tree/313f8f4cb67ef589638b289e0fea15176d54cbdf/2025-MPD-PVSA/MPD/2-component)
