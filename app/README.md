# MixIsoBench local workbench

From a checkout of MixIsoBench, install the package and browser dependencies in the same Python environment. Then run

```bash
python -m pip install -e .
python -m pip install -r app/requirements.txt
python -m streamlit run app/workbench.py --server.address=127.0.0.1 --browser.gatherUsageStats=false
```

Open the localhost address printed by Streamlit. Select **Synthetic example** and **Calculate predictions**. The example uses nine binary calibration compositions and seven separate evaluation compositions at 300 K and 1 bar. All four example input CSVs can be downloaded. The two-site generating equation and parameters appear in `demo.py`.

Select generalized BET to upload first-layer parameters and composition-specific dew points. The [anatase example](../examples/special/gbet_anatase) provides files for an O₂/N₂ mixture. The spreading-pressure-dependent adsorption NRTL and ordinary UNIQUAC routes accept their independent vacancy capacity and molecular structure parameters, respectively.

For a material of interest, select **Upload CSV files**. Supply two pure-component isotherms at the evaluation temperature and a table of mixture pressures and gas compositions. Binary-fitted models also need a separate calibration table. Input columns, units and the ideal-gas convention are shown in the app. Enter physical molecular-area ratios to evaluate the Chen forms. The catalog uses the same workflow IDs as the CLI.

Select a temperature, pressure and quantity to compare component loadings or adsorbed mole fractions. The detailed table and prediction CSV retain solver failures, missing inputs and extrapolation flags. The Talu SPD fit requires component-resolved calibration at four or more distinct binary compositions of one isobar, and produces adsorbed mole fractions on that isobar. The app reports loading errors when the evaluation table supplies held-out loadings. The synthetic example illustrates the interface; it supplies no experimental evidence about the models.

To run the browser smoke test and compare the example CSV byte-for-byte with the CLI output:

```bash
python -m pip install -e ".[test]"
python -m pytest app/test_workbench.py -q
```
