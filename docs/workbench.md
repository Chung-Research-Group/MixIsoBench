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

All tables are CSV files. They use the formats of the command line tool. See the [measured CALF-20 example](../examples/calf20_co2_n2/README.md) and the [synthetic example](../examples/synthetic/README.md). While no table is loaded, each table slot on the page shows the header line of its table. A click on a slot opens the file dialog. You can also drop a file on a slot. **Table formats** opens a sheet with the columns, a sample and a template of each table.

| Table | Columns | Use |
| --- | --- | --- |
| Pure isotherm, component 1 | `T_K`, `f_bar`, `q_mol_kg`; optional `material`, `component` | Necessary |
| Pure isotherm, component 2 | Same columns | Necessary |
| Binary states | `T_K`, `P_bar_abs`, `y1`; optional `q1_ref_mol_kg`, `q2_ref_mol_kg`, `q_total_ref_mol_kg` | Optional. Reference loadings permit a ranking. |
| Binary calibration | `T_K`, `P_bar_abs`, `y1`, `q1_ref_mol_kg`, `q2_ref_mol_kg` | Optional. RAST and Chen gL fit their interaction parameters to these states. |

Fugacity and pressure are in bar. Loading is absolute uptake in mol/kg. `y1` is the gas-phase mole fraction of component 1. The two area ratios are necessary only for the Chen generalized Langmuir workflows.

**Load example** loads the tables of the example that you select:

| Example | Tables | Source |
| --- | --- | --- |
| CALF-20: CO2 and N2 (measured) | `examples/calf20_co2_n2` | Nguyen et al., Chem. Eng. J. 442 (2022) 136263 |
| CALF-20: CO2 and N2, states at 22 °C (measured) | The same pure tables and `validation_22C.csv`. This example uses the heat fit. | The same paper |
| Synthetic: CO2 and CH4 | `examples/synthetic` | A two-site Langmuir equation |

A pure file can contain more than one temperature. The workbench uses the temperatures that the two pure files share.

### AIF files

The page and the command line tool also read Adsorption Information Files (AIF, data names of version 1.0.0).

- For a pure isotherm on the page, select one AIF file for each temperature. The page makes one table from the files. The command line tool reads one AIF file for each gas.
- The reader uses the adsorption branch. It does not use the desorption branch.
- The reader changes the units to bar and mol/kg. It reads Pa, kPa, MPa, bar, mbar, atm, torr and psi for pressure, and mol/kg, mmol/g, cm3(STP)/g, mg/g and g/g for loading. One cm3(STP) is 1/22414 mol. A mass unit needs the formula of the gas.
- The reader leaves out the points with zero pressure or negative loading.
- If a file gives excess or net loadings, the page shows a note. MixIsoBench needs absolute loadings and does not convert them.
- A mixture AIF with two components can be the **Binary states** table. If its components are in the opposite order of the pure tables, the page exchanges them.

The page shows what the reader changed. **Save as CSV** writes the table that the page made.

## Views

After a run, the top of the page shows the selected workflow in two rows.

- The first row has one control with the name of the workflow between two arrow buttons. The arrow buttons select the previous and the next workflow. Click the name to open the list of all workflows. A workflow that the screen excludes has the sign × in the list. You can also select a workflow in a table row.
- Next to the control are the position of the workflow (for example 5 / 8) and the tag *admitted* or *excluded* with the reason.
- The second row shows the model form and the fit of the workflow. The model form is a link to the paper that first gave the model. A workflow that fits an interaction parameter to binary loadings has the tag *binary-calibrated*.
- At the end of the second row are four scores: the pure-fit NRMSE, the distance to the consensus and, if binary reference loadings are loaded, the mean error (Mean APE) and the rank.

**Data.** The view has three steps: **Tables**, **Workflows** and **Run**. For the default path, load the tables and select **Run**. You do not have to open a part or change an option.

- **Tables.** Select an example and **Load example**, or put your files in the four table slots. **Clear** removes all tables. When the two pure tables are loaded, one line shows the material, the gases, the temperatures and the number of binary states. Two charts show the loaded isotherms of each gas at each temperature. A dashed line shows a temperature that only one file has. **Linear** and **Log** change the axes of the two charts.
- **Workflows.** **Pure data** selects the workflows that need only the pure isotherms. This is the default. **All** selects each workflow that has its inputs. **None** removes the selection. The part **List** is closed at first. Its head shows the number of selected workflows. Open **List** to select workflows one at a time or one family at a time. Point at a workflow ID to see its model form and fit. The small arrow (↗) after a workflow ID is a link to the paper that first gave the model. The two area ratios are at the end of the part.
- **Run.** If the pure tables have more than one temperature, the temperature buttons are in this row. If they have one temperature, the button is in the part **Grid**. The switch **Temperature fit** is also in this row. The part **Grid** is closed at first. Its head shows the present values, for example "17 pressures, 0.001 to 80 bar, log; 15 compositions, y1 0.05 to 0.95". Open **Grid** to change P min, P max, the number of pressures, their spacing (Log or Linear), y1 min, y1 max and the number of compositions.

**Run** fits the workflows, calculates the surfaces and, if binary states are loaded, scores them. Each temperature has its own fits, thus the time of a run increases with the number of temperatures. The default pressure range is the range that the two pure isotherms cover at each selected temperature. If the binary states have six pressures or fewer, the grid also contains these pressures.

**Temperature.** If the run has more than one temperature, a row of buttons at the top selects the temperature of all views. A temperature without pure data has the text *(fit)*, for example "295.15 K (fit)".

**Temperature fit.** The switch **Temperature fit** is off at first. Then the page fits the pure isotherms at each temperature separately, as the command line tool does by default. Set the switch on to give the pure fit a temperature term. The view then shows two methods, **Heat fit** and **Site energies**. The first is the default. The two methods need pure isotherms at two temperatures or more for each gas. If a gas has fewer temperatures, the switch is disabled. With the heat fit, the view also shows the reference temperature **T ref**. With each of the two methods, it shows the field **Other temperatures**. A workflow with a temperature term also gives results at the temperatures that you write in this field, and at binary states whose temperature has no pure data. Results at a temperature outside the measured range are an extrapolation. Set the switch off to fit each temperature again.

*Heat fit* uses the Clausius-Clapeyron method of HeatFit in AIM (Hassan et al., Comput. Phys. Commun. 319 (2026) 109944, <https://github.com/Chung-Research-Group/AIM>). The method has four steps:

1. Fit the workflow at the reference temperature T ref.
2. For each other temperature, find the factor θ on the fugacity that brings the measured loadings onto the isotherm at T ref.
3. Fit one heat ΔH for each gas to θ = exp(−ΔH/R (1/T − 1/T ref)).
4. Fit the workflow again to the data of all temperatures at the scaled fugacities.

The prediction at a temperature T is the prediction of this model at the component fugacities θ1 f1 and θ2 f2. The heat ΔH does not change with loading or temperature. The method does not use the form of the isotherm, so each workflow gets a temperature term. For the ideal adsorbed solution theory and the explicit Langmuir forms, the scaled fugacities give the same result as pure isotherms with the scaled affinities. For the other workflows, it is the same assumption: the workflow has no other temperature term.

The default T ref is the lowest temperature that both gases have, as in AIM. Step 3 uses the deviations of θ, and θ is larger at a lower temperature. Thus the low temperatures have the most weight, and ΔH changes with T ref. On the command line, `--equal-temperature-weights` uses ln θ in step 3. Each temperature then has the same weight. A tabulated isotherm cannot use step 4, so the tabulated control keeps the table at T ref.

*Site energies* fits all temperatures of a gas together for the 18 workflows whose pure isotherm is a Langmuir or a dual-site Langmuir isotherm. Each affinity is b(T) = b0 exp(−ΔU/(RT)). The saturation capacities do not change with temperature. The fit keeps each capacity between 0.001 and 1000 times the largest loading of the data. These workflows have the tag ΔU. The other workflows have no temperature term in this mode. They fit each temperature and give no result at a temperature without pure data.

`mixisobench heat` writes the heats without a prediction. The table has ΔH of each gas for each workflow, the RMSE of θ, and θ at each temperature. With `--virial N_A N_B`, it also fits the virial equation of HeatFit, ln f = ln q + (1/T) Σ a_i q^i + Σ b_j q^j, and writes the heat R Σ a_i q^i at nine loadings. Use the virial heat to see if the heat changes with loading.

**Inputs for the greyed workflows.** A greyed workflow in the part **List** does not have all its inputs. Click a tag to read its explanation. The tag *binary* shows a workflow that fits an interaction parameter to measured binary loadings. Load a **Binary calibration** table for these workflows. The tag *areas* shows the Chen generalized Langmuir workflows. They need two area ratios. R1 is the surface area that one adsorbed molecule of gas 1 covers, divided by the area of one vacant site. R2 is the same for gas 2. The ratios have no unit. The page has no values for a gas. Give the values for your adsorbent in the fields R1 and R2 at the end of the part **List**, or select **1 and 1** for molecules that cover one site each. The tag *CLI* shows a workflow that needs an input that the page does not take. Use the command line tool for these workflows.

**Screen.** The screen removes workflows that cannot be correct for these data. A workflow is admitted if it obeys all three conditions:

- It gives a prediction at each grid state.
- Its response matrix has no negative eigenvalue at the tested states.
- Its mean pure-fit NRMSE is not more than the larger of *factor* × best NRMSE and *floor*. The defaults are 2 and 1%.

The first line of the view gives the number of admitted workflows and the NRMSE limit. The part **Limits** is closed at first. Its head shows the factor and the floor. Open **Limits** to change the two values. The screen is calculated again immediately.

The table shows for each workflow the check box **Use**, the workflow ID, the model form, the pure-fit NRMSE of each gas and the tag *admitted* or *excluded* with the reason. The model form is a link to the paper that first gave the model. Click a row to select the workflow. You can include or exclude a workflow with its check box. The reason next to the tag is then *included by hand* or *excluded by hand*, and the head of the part **Limits** shows the number of manual choices. **Reset manual choices** in the part **Limits** removes these choices.

The switch **All columns** adds these columns:

- The number of grid states that are outside the pure range.
- If the run has more than one temperature, the number of temperatures at which the workflow passes.
- With the heat fit, ΔH of each gas in kJ/mol. With the site energies, ΔU of each site.

The two charts below the table show the pure-component limit of the selected workflow with the pure data. **Log** and **Linear** change their axes. At a temperature without pure data, the pure-fit NRMSE compares the fit with the pure data of all temperatures.

**Surface.** The two maps show the loading of each gas as a function of total pressure and composition. Select the workflow or the consensus as the source. Click a map to move the cross-sections: loading as a function of pressure at one composition, and loading as a function of composition at one pressure. One line below the maps shows the values at the pointer or at the selected state. **How to read the maps** explains the signs on the maps. In the group **Download**, **CSV** writes the grid with the two loadings and the partial fugacities. If the run has more than one temperature, **CSV, all temperatures** writes the grids of all temperatures to one file. The view then also has the part **Against temperature** below the cross-sections. The part is closed at first. Open it to see two charts of the loading at the selected state as a function of temperature.

**Diagrams.** The view shows four charts at the selected temperature for the selected workflow, the consensus and a maximum of four workflows that you add:

- The adsorbed-phase mole fraction x1 = q1 / (q1 + q2) as a function of the gas-phase mole fraction y1 at one pressure.
- The selectivity (x1/x2) / (y1/y2) as a function of y1 at one pressure.
- The selectivity as a function of total pressure at one composition.
- The spreading pressure of each pure gas, ψ = ∫ q d ln f, as a function of fugacity. The integral uses the pure-component limit of the selected workflow. Below the first pure data point, the isotherm is linear.

Select the pressure in **Pressure**. Add a workflow in **Compare with**. A button with the sign × removes it. Each chart has its legend in a box below the plot. Rings show the binary reference loadings near the selected pressure or composition.

**Consensus.** The consensus surface is the median over model forms. Each form first takes the median of its admitted workflows. Thus a form with many variants has one vote. The representative is the admitted workflow nearest to the consensus surface. The box at the top of the view gives the representative, the number of admitted workflows and forms, the median spread and the part of the grid with a spread below 5%. **Consensus surface** and the button with the name of the representative open the **Surface** view with that source. Below the box are a map of the spread between the forms and three parts:

- **Distance to consensus** is open at first. Its table gives the distance of each workflow to the consensus surface. Click a row to select the workflow.
- **Across temperatures** is on the page if the run has more than one temperature. It is closed at first. Its table gives the result at each temperature. Click a row to select the temperature. A process uses one model in its full temperature range. Thus the part also gives the number of workflows that pass the screen at each temperature and, of these, the workflow nearest to the consensus on average.
- **States to measure** is closed at first. It lists the grid states with the largest spread. The map shows these states as rings. **Download table** writes them to a file.

**Ranking.** If the binary states have reference loadings, this view ranks the workflows on the states that all compared workflows support. It gives the MAPE or the MAE of each gas and of the total loading. Select the metric at the top of the view. The three downloads are the same tables as the output files of `mixisobench predict`. Click a row to select the workflow. The part **Predicted against reference** is closed at first. Open it to see two charts of the predicted loadings as a function of the reference loadings, and a table of the states, for the selected workflow.

**Help** opens a sheet with the explanations of the page. The sheet has one heading for each view and a heading *General*. A word with a dotted line opens its explanation when you click it. Click an *admitted* or *excluded* tag to see the reason for that workflow. The Escape key closes an explanation and a sheet.

**Parts that open.** A line with an arrow at its start is the head of a part that you can open and close. The head shows a summary of the content. The page keeps each part open or closed until you load the page again.

**Model names.** In the header and in the table of the **Screen** view, the name of a model form is a link with a thin line below it. In the part **List** of the **Data** view, the link is the small arrow (↗) after the workflow ID. The link opens the paper that first gave the model in a new browser tab.

**Chart text.** The text of the charts uses the Computer Modern font of LaTeX. The tick numbers of one axis have the same number of decimals. A logarithmic axis shows powers of ten. If the axis has less than one decade, it shows numbers such as 50, 100 and 200. A chemical formula has subscript digits in the charts, in the tables and in the other text of the page, for example CO₂.

## Select a workflow without binary data

Agreement between models is not evidence of accuracy. Many forms use the ideal-solution assumption, and they can be incorrect together. Pure data alone cannot show which admitted workflow is the most accurate. Use this procedure:

1. Use the **Screen** view to remove the workflows that fail.
2. Look at the spread on the **Consensus** view for your pressures and compositions. If the spread is small, the admitted forms give the same result. Then use the representative or the consensus surface.
3. If the spread is large, get binary reference loadings at a small number of states. The part **States to measure** of the **Consensus** view gives states with a large spread and a table for the results. Include the full range of pressures and compositions that you will use. A ranking at one composition does not always apply at a different composition.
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

- The workbench calculates binary mixtures.
- The heat fit uses one heat for each gas. This heat does not change with loading or temperature.
- With the site energies, only the Langmuir and dual-site Langmuir workflows have a temperature term. The other workflows then give results only at the temperatures of the pure data.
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
