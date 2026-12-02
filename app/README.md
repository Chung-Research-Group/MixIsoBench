# Streamlit demo

This folder holds the Streamlit demo of MixIsoBench, a small app that runs on your computer. The demo calls the same function as `mixisobench predict`. It fits the selected workflows to two pure isotherms, predicts the binary loadings at the states of a table and shows the results in your browser.

For the full calculation in your browser, use the workbench (`mixisobench app`). Its screening tests the thermodynamic consistency of each workflow: the pure-component limits, the stability of the response matrix and the symmetry that the Gibbs adsorption equation requires. The table below gives the differences.

## Run the demo

From the repository root:

```bash
python -m pip install -e .
python -m pip install -r app/requirements.txt
python -m streamlit run app/workbench.py --server.address=127.0.0.1 --browser.gatherUsageStats=false
```

Open the local address that Streamlit prints.

## Use the demo

1. Select the input data:
   - **Synthetic example**: two Langmuir sites, components A and B, 300 K and 1 bar. Nine binary compositions are for the calibration and seven other compositions are for the evaluation. `demo.py` gives the equation and the parameters. You can download the four input tables. The example shows how the demo works. It gives no experimental evidence about the models.
   - **Upload CSV files**: two pure isotherms at the evaluation temperature and a table of mixture states (pressure and gas composition). The binary-fitted workflows also need a separate calibration table. The demo shows the columns and the units.
2. Select the workflows. The workflow IDs are the same as in the command line tool.
3. Give the additional inputs that the demo asks for. Some workflows need them: the molecular-area ratios of the Chen forms, a gBET file with the first-layer parameters and the dew points (the [anatase example](../examples/special/gbet_anatase/README.md) has one), the reference vacancy capacity of SPD-aNRTL, the UNIQUAC volume and surface parameters, the CAMT site capacity, or a Wilkins assessment (optional).
4. Select **Calculate predictions**.

The plot shows a component loading or an adsorbed mole fraction against the gas mole fraction, at the temperature and pressure that you select. The table and the prediction CSV keep the status of each row: solver failures, missing inputs and extrapolation. If the evaluation table has reference loadings, the demo also shows the loading errors on the common held-out states. The Talu SPD fit needs component-resolved calibration at four or more different binary compositions on one isobar. It gives adsorbed mole fractions on that isobar only.

## Demo and browser workbench

| | Streamlit demo (`app/`) | Browser workbench (`mixisobench app`) |
| --- | --- | --- |
| Where it runs | A local Python process with Streamlit | The browser, with Pyodide. One HTML file, no server. |
| What it calculates | The predictions of `mixisobench predict` at the states of a table, and the errors against reference loadings | Fits, loading surfaces on a grid, screening, the consensus of the model forms and the ranking against binary data |
| Thermodynamic consistency | No test | Screening tests each workflow: the pure-component limits, the stability of the response matrix and the symmetry that the Gibbs adsorption equation requires |
| Additional inputs | Dew points for gBET, UNIQUAC parameters and the other inputs in step 3 | Some of these inputs only. The command line tool takes all of them. |
| Installation | Streamlit and its dependencies | Nothing in addition to MixIsoBench |

See the [workbench guide](../docs/guides/workbench.md) for the browser workbench.

## Test the demo

The test runs the demo without a browser. It also makes sure that the predictions of the demo are byte for byte the same as the CLI output. Install Streamlit first (see above), then run:

```bash
python -m pip install -e ".[test]"
python -m pytest app/test_workbench.py -q
```
