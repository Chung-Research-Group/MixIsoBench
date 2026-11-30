# Workbench

The workbench is a browser app for MixIsoBench. It fits the selected workflows to two pure isotherms and shows the binary loading surfaces. It also helps you to select a workflow when you have no binary data, and it ranks the workflows when you have binary reference loadings.

The page runs this package in the browser with [Pyodide](https://pyodide.org). The fits and the scores are those of `mixisobench predict`. Your tables stay in the browser.

## Start the workbench

```sh
python -m pip install .
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it in your browser. The file contains the app and the package source. You can copy it to another computer or put it on a web server.

| Option | Use |
| --- | --- |
| `--output PATH` | Write the page to a different file. |
| `--no-open` | Write the page and do not open a browser. |
| `--pyodide-url URL` | Load Pyodide, numpy and scipy from a different location, for example from a mirror on your network. |

On the first start, the page downloads the Python runtime (about 35 MB) from jsDelivr. The browser keeps a copy for later starts.

Open the file in a web browser (Chrome, Edge, Firefox or Safari) on a computer with internet access. The page runs Python in a web worker. If a viewer blocks web workers, the page runs Python on the page thread. Then the page pauses during each fit. If a viewer also blocks the download of the Python runtime, the page shows the cause. Then download the file and open it in a web browser.

### Publish the workbench with GitHub Pages

The workflow `.github/workflows/pages.yml` builds the page and deploys it to GitHub Pages.

1. In the repository settings, open **Pages** and set **Source** to **GitHub Actions**.
2. Open **Actions**, select **Workbench** and select **Run workflow**.
3. To deploy on each push to `main`, add the repository variable `DEPLOY_WORKBENCH` with the value `true`.

GitHub Pages for a private repository needs a paid GitHub plan. The test workflow also stores the page as the build artifact `mixisobench-workbench`.

## Input tables

All tables are CSV files. They use the formats of the command line tool. See the [synthetic example](../examples/synthetic/README.md).

| Table | Columns | Use |
| --- | --- | --- |
| Pure isotherm, component 1 | `T_K`, `f_bar`, `q_mol_kg`; optional `material`, `component` | Necessary |
| Pure isotherm, component 2 | Same columns | Necessary |
| Binary states | `T_K`, `P_bar_abs`, `y1`; optional `q1_ref_mol_kg`, `q2_ref_mol_kg`, `q_total_ref_mol_kg` | Optional. Reference loadings permit a ranking. |
| Binary calibration | `T_K`, `P_bar_abs`, `y1`, `q1_ref_mol_kg`, `q2_ref_mol_kg` | Optional. RAST and Chen gL fit their interaction parameters to these states. |

Fugacity and pressure are in bar. Loading is absolute uptake in mol/kg. `y1` is the gas-phase mole fraction of component 1. The two area ratios are necessary only for the Chen generalized Langmuir workflows.

**Load example** loads the tables of `examples/synthetic`.

## Views

After a run, the top of the page shows the selected workflow with its pure-fit NRMSE, its distance to the consensus and, if binary reference loadings are loaded, its error and rank. Select a workflow in the list at the top, with the arrow buttons, or in a table row.

**Data.** Load the tables, select the workflows and set the grid of total pressure and composition at one temperature. Point at a workflow ID to see its model form and fit. **Run** fits the workflows, calculates the surfaces and, if binary states are loaded, scores them.

**Screen.** The screen removes workflows that cannot be correct for these data. A workflow is admitted if it obeys all three conditions:

- It gives a prediction at each grid state.
- Its response matrix has no negative eigenvalue at the tested states.
- Its mean pure-fit NRMSE is not more than the larger of *factor* × best NRMSE and *floor*. The defaults are 2 and 1%.

You can change the two limits. You can also include or exclude a workflow with its check box. The two charts show the pure-component limit of the selected workflow with the pure data.

**Surface.** The two maps show the loading of each gas as a function of total pressure and composition. Select the workflow or the consensus as the source. Click a map to move the cross-sections: loading as a function of pressure at one composition, and loading as a function of composition at one pressure. **Download CSV** writes the grid with the two loadings and the partial fugacities.

**Consensus.** The consensus surface is the median over model forms. Each form first takes the median of its admitted workflows. Thus a form with many variants has one vote. The representative is the admitted workflow nearest to the consensus surface. The view also shows the spread between the forms and the grid states with the largest spread.

**Ranking.** If the binary states have reference loadings, this view ranks the workflows on the states that all compared workflows support. It gives the MAPE and the MAE of each gas and of the total loading. The three downloads are the same tables as the output files of `mixisobench predict`.

**About** gives the definitions.

## Select a workflow without binary data

Agreement between models is not evidence of accuracy. Many forms use the ideal-solution assumption, and they can be incorrect together. Pure data alone cannot show which admitted workflow is the most accurate. Use this procedure:

1. Use the **Screen** view to remove the workflows that fail.
2. Look at the spread on the **Consensus** view for your pressures and compositions. If the spread is small, the admitted forms give the same result. Then use the representative or the consensus surface.
3. If the spread is large, get binary reference loadings at a small number of states. The **Consensus** view gives states with a large spread and a table for the results. Include the full range of pressures and compositions that you will use. A ranking at one composition does not always apply at a different composition.
4. Load the completed table as **Binary states** and use the **Ranking** view.

A process calculation with each candidate workflow is the final test of a selection.

## Definitions

| Term | Definition |
| --- | --- |
| Pure-fit NRMSE | Root-mean-square deviation between the pure data and the workflow with the other gas absent, divided by the largest pure loading of that gas. |
| Negative eigenvalue | The symmetric part of the response matrix ∂n_i/∂ln f_j has a negative eigenvalue. The page calculates the matrix by central differences at each second grid node. |
| Outside pure range | The prediction uses a pure-component fugacity outside the measured range of that gas. |
| Spread | Half the difference between the 84th and the 16th percentile of the form medians, as a percentage of the consensus loading. |
| Distance | Mean over the grid of the two component deviations from the consensus surface. |

## Limits

- The workbench calculates binary mixtures at one temperature for each run.
- Gas-phase fugacities are ideal: f1 = y1 P and f2 = (1 − y1) P.
- The grid has a maximum of 41 pressures and 41 compositions.
- The EES and generalized Langmuir workflows use component 1 and component 2 differently. Their predictions change if you exchange the two pure files.

## Use the driver from Python

The page calls `mixture_isotherms.web`. You can use the same class in a script or a notebook:

```python
from pathlib import Path

import numpy as np
from mixture_isotherms.web import Session

example = Path("examples/synthetic")
session = Session((example / "pure_1.csv").read_text(), (example / "pure_2.csv").read_text())
session.analyze(["IAST_DSL", "DSL_free_aligned", "VST_Wilson_shared"], 300.0,
                pressures=np.geomspace(0.05, 5.0, 9), y1=np.linspace(0.1, 0.9, 9))
report = session.report()
print(report["representative"], report["spread_summary"])
Path("surface.csv").write_text(session.surface_csv("IAST_DSL"))
```

## Change the app

The app is a React project in `workbench/`. It is built with Vite into one HTML file, `src/mixture_isotherms/app/workbench.html`. `mixisobench app` adds the package source to this file. Node.js 22 is necessary to change the app. It is not necessary to use the app.

```sh
cd workbench
npm install
npm run dev      # development server, uses the package source in ../src
npm run build    # writes ../src/mixture_isotherms/app/workbench.html
```

Commit the built file together with the React source. The test workflow builds the app and fails if the committed file is not the same as the build.

| Path | Content |
| --- | --- |
| `workbench/src/App.jsx` | State, top bar and views |
| `workbench/src/views/` | One file for each view |
| `workbench/src/charts/` | Line chart and map in SVG |
| `workbench/src/worker.js`, `engine.js` | Python worker and the calls to it |
| `src/mixture_isotherms/web.py` | Python driver that the worker calls |
