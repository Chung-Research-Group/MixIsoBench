# Workbench

This guide shows how to start the workbench, load your tables and use each step and each view.

The workbench is a browser app for MixIsoBench. It fits the selected workflows to two pure-component isotherms, screens them and shows the binary loading surfaces. It helps you to select a workflow when you have no binary data. When you have binary reference loadings, it ranks the workflows and calibrates the consensus.

The page runs this package in the browser with [Pyodide](https://pyodide.org). The fits and the error metrics are those of `mixisobench predict`. Your tables stay in the browser.

## Start the workbench

```sh
python -m pip install .
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it in your browser. The file contains the workbench and the package source. You can copy it to another computer or put it on a web server.

| Option | Use |
| --- | --- |
| `--output PATH` | Write the page to a different file. |
| `--no-open` | Write the page and do not open a browser. |
| `--pyodide-url URL` | Load Pyodide, numpy and scipy from a different location, for example from a mirror on your network. |

On the first start, the page downloads the Python runtime (about 35 MB) from jsDelivr. The browser keeps a copy for later starts. Use a web browser (Chrome, Edge, Firefox or Safari) with internet access. If a file viewer blocks the download or the web worker, download the file and open it in a web browser.

### Publish the workbench with GitHub Pages

The workflow `.github/workflows/pages.yml` builds the page and deploys it to GitHub Pages.

1. In the repository settings, open **Pages** and set **Source** to **GitHub Actions**.
2. Open **Actions**, select **Workbench** and select **Run workflow**.
3. To deploy on each push to `main`, add the repository variable `DEPLOY_WORKBENCH` with the value `true`.

GitHub Pages for a private repository needs a paid GitHub plan. The test workflow also stores the page as the build artifact `mixisobench-workbench`.

## Input tables

All tables are CSV files in the formats of the command line tool. **Table formats** on the page gives the columns, a sample and a template of each table. See also the [measured CALF-20 example](../../examples/calf20_co2_n2/README.md) and the [synthetic example](../../examples/synthetic/README.md).

| Table | Columns | Use |
| --- | --- | --- |
| Pure-component isotherm, component 1 | `T_K`, `f_bar`, `q_mol_kg`; optional `material`, `component` | Necessary |
| Pure-component isotherm, component 2 | Same columns | Necessary |
| Binary data | `T_K`, `P_bar_abs`, `y1`; optional `q1_ref_mol_kg`, `q2_ref_mol_kg`, `q_total_ref_mol_kg` | Optional. Reference loadings permit a ranking. |
| Binary calibration | `T_K`, `P_bar_abs`, `y1`, `q1_ref_mol_kg`, `q2_ref_mol_kg` | Optional. The workflows with the tag *binary* fit their binary interaction parameters to these data points. These data points must not be in the **Binary data** table. |

Fugacity and pressure are in bar. Loading is the absolute amount adsorbed in mol/kg. `y1` is the gas-phase mole fraction of component 1. A pure-component file can contain more than one temperature. The workbench uses the temperatures that the two pure-component files share.

In step 2, **Extra inputs for some workflows** accepts a CAMT site capacity (mol/kg) and a JSON file of material-, component- and temperature-specific structural inputs. It also accepts a saturation fugacity (bar) for each gas and temperature of the run: the extended BET workflows (`BET_*`, `DBET_*`) then hold their multilayer constant at 1/f<sub>sat</sub> instead of fitting it, as `--saturation-fugacity` does on the command line. Well below the critical point, f<sub>sat</sub> is close to the vapor pressure. An empty field keeps the fitted constant, and the fields are not available with the heat fit. The [CAMT note](../models/camt-vsm-anrtl.md) and the [note on heterogeneous sites and zeolite cages](../models/zeolite-models.md) give these inputs.

The page has three examples:

| Example | Tables | Source |
| --- | --- | --- |
| CALF-20: CO2 and N2 (measured) | `examples/calf20_co2_n2` | Nguyen et al., Chem. Eng. J. 442 (2022) 136263 |
| CALF-20: CO2 and N2, binary data at 22 °C (measured) | The same pure-component tables and `validation_22C.csv`. This example uses the heat fit. | The same paper |
| Synthetic: CO2 and CH4 | `examples/synthetic` | A two-site Langmuir equation |

### AIF files

The page and the command line tool also read Adsorption Information Files (AIF, data names of version 1.0.0).

- For a pure-component isotherm on the page, select one AIF file for each temperature. The page makes one table from the files. The command line tool reads one AIF file for each gas.
- The reader uses the adsorption branch. It does not use the desorption branch.
- The reader changes the units to bar and mol/kg. It reads Pa, kPa, MPa, bar, mbar, atm, torr and psi for pressure, and mol/kg, mmol/g, cm3(STP)/g, mg/g and g/g for loading. One cm3(STP) is 1/22414 mol. A mass unit needs the formula of the gas.
- The reader leaves out the points with zero pressure or negative loading.
- If a file gives excess or net loadings, the page shows a note. MixIsoBench needs absolute loadings and does not convert them.
- A mixture AIF with two components can be the **Binary data** table. If its components are in the opposite order of the pure-component tables, the page exchanges them.

The page shows what the reader changed. **Save as CSV** writes the table that the page made.

## Views

The page has a start view and three steps. The top bar shows the steps: **1 Data**, **2 Models** and **3 Results**. A step with a check mark is complete. Select a step to open it. Select the logo to go back to the start view. The page keeps the loaded tables and the results.

**Help** on the page explains each control and each term. A word with a dotted line below it shows its explanation when you select it.

### Start

The start view gives two ways to start. **Start with an example** loads the tables of an example and opens step 1. **Load my data** opens step 1 without tables. After the tables are loaded, the start view shows what is loaded and has a button to continue. Below the three steps, **A short history of mixture models** shows the models of the library by the decade of their first paper and the first model of each family. Point to a bar to list the models of that decade. A double-click on the bar (a tap on a touch screen, or Enter) keeps the list open, and each model in it then links to its paper.

### Step 1: Data

Load the two pure-component isotherms (**Gas 1** and **Gas 2**). The **Binary data** table and the **Binary calibration** table are optional. Select a box to choose a file, or put a file on the box. **Table formats** gives the columns, a sample and a template of each table. After the load, the view shows the material, the two gases, the temperatures and the pure-component isotherms. **Next: Models** opens step 2.

### Step 2: Models

**Models to run.** The default selection is the workflows that need only the pure-component isotherms. **All** selects each available workflow, and **None** clears the selection. The line next to these buttons gives the number of selected workflows. **Model families** shows the eight families as cards, each with a schematic of how its models describe the mixture. Select a card to select each available workflow of the family, and select it again to clear them. The mark of a card shows whether all, some or none of these workflows are selected. **Workflow list** shows the workflows by family. Open a family to select single workflows. The filter finds a workflow by ID, model, fit or family. The name of a model is a link to the paper that first gave the model.

A workflow that does not have all its inputs cannot be selected. Its row tells you the input that it needs.

| Tag | Necessary input |
| --- | --- |
| *binary* | A **Binary calibration** table. The workflow fits a binary interaction parameter to measured binary loadings. |
| *areas* | Two area ratios, for the Chen generalized Langmuir workflows. R1 is the surface area that one adsorbed molecule of gas 1 covers, divided by the area of one vacant site. R2 is the same for gas 2. The page has no values for a gas. Use 1 and 1 for molecules that cover one site each. |
| Command line tool only | An input that the page does not take. Use the command line tool. |

**Compose a workflow.** This part makes a workflow from three parts: a mixture model, a pure-component isotherm for each gas and a fitting procedure. Select **Add and select**. If the combination is a workflow of the library, the page selects that workflow. Otherwise the new workflow goes into the list under **Composed workflows**. Its ID starts with `C-`. [Mixture models, parts and IDs](composer.md)

**Wilkins DSBET.** Select workflow 67 (`Wilkins_selected`) to calculate the two mixture loadings. If a site pairing is unresolved, inspect the candidate predictions and their range. To use your own pure-component fit assessment or coadsorption evidence, select **Wilkins fit and pairing options**. A dialog opens. Record the assessment for the relevant temperature and select **Use in mixture predictions**. [Workflow and F-200 example](../models/wilkins.md)

**Conditions.** A first run needs no change here. The buttons select the temperatures of the run. Each temperature has its own fits. Thus the time of a run increases with the number of temperatures. **Temperature fit** is described [below](#temperature-fit). **Grid of pressures and compositions** sets the grid. The default pressure range is the range that the two pure-component isotherms cover at each selected temperature. If the binary data points have six pressures or fewer, the grid also contains these pressures. If they have eight compositions or fewer, the grid also contains these compositions. **Also at y1** adds compositions that you list, for example 0.15 for a flue gas. **Extra inputs for some workflows** accepts the CAMT site capacity, the model parameters file, and the saturation fugacities of the BET workflows.

**Run** fits the workflows, calculates the loadings over the grid and, if binary data are loaded, ranks the workflows by their error. The line next to the button tells you what a run calculates. After the run, the page opens the Overview.

### Step 3: Results

The results have five sections: **Overview**, **Consensus**, **Screening**, **Ranking** and **Explore**. If the run has more than one temperature, a switch next to the sections selects the temperature of the results.

**Overview.** The view gives the result in short. A chart shows the consensus selectivity with its band as a function of composition at one total pressure, with the measured binary data points. The line below the chart gives the width of the band as a factor. The view also gives the number of retained workflows, the number of models in the consensus, the spread of the loadings and the representative workflow. With binary data, it names the workflow with the smallest error and gives the number of measured selectivities inside the band. **Next steps** opens the maps of the consensus, the points to measure and the screening. **Downloads** has the loadings of all workflows, the consensus loadings and the fit parameters.

**Consensus.** The consensus loading is the median over models of the median over the retained workflows of each model. Thus a model with many workflows has the same weight as a model with one. The representative workflow is the retained workflow nearest to the consensus. The view shows a map of the spread between the models and the distance to consensus of each workflow. The other parts of the view are closed at first: **IAST with the band**, **Calibrated with binary data**, **Selectivity at the binary data points**, **Points to measure** (the grid points with the largest spread) and, if the run has more than one temperature, **Across temperatures** (a table with the result at each temperature). The line of a closed part gives its result in short. A process uses one model in its full temperature range. Thus the table also gives the number of workflows that screening retains at each temperature and, of these, the workflow nearest to the consensus on average.

**IAST with the band.** Experimental papers mostly report the IAST selectivity alone. This part of the Consensus view gives the selectivity of one IAST workflow with the 16th to 84th percentile of the selectivity of the retained models. The default workflow is `IAST_DSL`, if the run has it. The results give the number of grid points where the IAST selectivity is inside, above and below the band, the width of the band as the median ratio S84/S16, the median ratio of the IAST selectivity to the consensus selectivity and, at binary data points with a measured selectivity, the mean |ln(S / S measured)| of IAST and of the consensus. The chart shows the selectivity as a function of composition at one pressure. The switch **Consensus band** shows or hides the band in the chart, and in the selectivity charts of the Maps and Diagrams views. The results do not change. **Download table** writes the IAST selectivity, the consensus selectivity and the band at each grid point, with the position of IAST (inside, above or below). **Open in Diagrams** shows the same workflow and pressure in the Diagrams view. IAST is one of the models in the consensus. With few models, the highest and the lowest model medians are often outside the 16th to 84th percentile, so a position outside the band does not show that IAST is incorrect. A narrow band shows that the retained models agree, not that they are accurate. A wide band shows that the pure-component isotherms are not sufficient to predict the selectivity: report the band with the IAST value, or measure a few binary data points.

**Calibrated with binary data.** If the **Binary data** table has measured loadings at the temperature of the view, the Consensus view also gives a calibrated consensus. Each retained workflow gets a weight from its error at these data points, compared with the relative uncertainty of the measured loadings that you give for each gas (default 10%). Before the comparison, each model has the same weight, shared by its retained workflows. The calibrated surface is the weighted geometric mean of the workflows. The panel gives the weight and the error of each workflow, the effective number of workflows, and the validation error (**Validation error**). For this error, each binary data point in turn is left out of the calibration, and the weights from the other data points predict it. **Maps of the calibrated consensus** opens its maps in the Explore section. The weights use only the binary data points of the table, so check the result at the pressures and compositions that you will use. [Equations and the CALF-20 check](calibrated-consensus.md)

**Selectivity at the binary data points.** This table of the Consensus view (with a CSV download) gives, for each binary data point at this temperature, the measured selectivity, the consensus selectivity and its band. With calibration, the last column (**Calibrated, data point left out**) gives the selectivity at the data point that is left out, from the weights of the other data points. The note above the table counts the data points where the measured selectivity is inside the band.

**Screening.** Screening uses the pure-component isotherms only. The stability test retains a workflow if it obeys the two conditions:

- Its calculation fails at no grid point. A workflow that uses the pure-component tables directly gives no value at a grid point that needs the tables outside their range. This is not a failure.
- The symmetric part of its Jacobian matrix, J_ij = ∂q_i/∂ln f_j, has no negative eigenvalue at the tested grid points.

**Limits** below the table has two optional conditions. Both are off by default.

**Exclude a workflow that fails the symmetry test.** This switch adds the symmetry test. The Gibbs adsorption equation makes J12 = ∂q1/∂ln f2 equal to J21 = ∂q2/∂ln f1. The symmetry test uses the Jacobian matrix of the stability test, at the same grid points. A workflow fails at a grid point if J12 and J21 differ by more than 0.1% of the largest element of the matrix. **All columns** shows the number of grid points where a workflow fails (column **Not symmetric**). The line below the switch gives the number of workflows that fail at one grid point or more. When the switch is on, screening excludes these workflows. **How the tests work** at the top of the view opens an explanation of the three consistency conditions. [Thermodynamic consistency](thermodynamic-consistency.md)

**Exclude a workflow above the NRMSE limit.** When this switch is on, the mean NRMSE of the pure-component fit of a workflow must not be more than the larger of *factor* × best NRMSE and *floor*. The defaults are 2 and 1%. The best NRMSE is the smallest value of the workflows that fit an equation to the pure-component data. A workflow that uses the pure-component tables directly (`Cook_Basmadjian`, `IAST_tabulated`) has an NRMSE of zero and does not set it. In the measured CALF-20 example, a small pure-component fit error did not go with a small error in the mixture. The limit removed the workflows that were nearest to the measured N2 loadings ([calibrated consensus](calibrated-consensus.md)). Thus the page shows the NRMSE of each workflow, but by default the NRMSE does not exclude a workflow.

**Fit parameters** downloads the fitted parameters of every workflow of the run as JSON: the equation and parameters of each pure-component fit (Langmuir (q, b), DSL (q_high, b_high, q_low, b_low), Toth (q, b, t), with q in mol/kg and b in 1/bar), the parameters of the other workflows with the names of the implementation, and the module whose documentation gives their order and units. To include or exclude a workflow by hand, use its check box in the column **Use**. **All columns** adds the number of grid points outside the pure-component range, the number of temperatures at which the workflow passes, and ΔH or ΔU of the temperature fit. Select a row to see the pure-component limit of that workflow with the pure-component data in two charts. **Explore this workflow** opens the maps of the workflow. At a temperature without pure-component data, the NRMSE of the pure-component fit compares the fit with the pure-component data of all temperatures.

**Ranking.** If the binary data points have reference loadings, this view ranks the workflows on the data points that all compared workflows support. It gives the MAPE or the MAE of each gas and of the total loading. The three downloads are the same tables as the output files of `mixisobench predict`. **Predicted against reference** shows the data points of the selected workflow. Without binary data, the view tells you what the ranking needs.

**Explore.** This section shows one workflow, the consensus or the calibrated consensus in detail. It has two views, **Maps** and **Diagrams**. In Maps, **Show** selects what the maps show. For a workflow, the bar has the list of the workflows with buttons for the previous and the next workflow, and the four error metrics of the workflow.

**Maps.** The two maps show the loading of each gas as a function of total pressure and composition. Click a map to move the selected grid point. **Cross-sections** shows the loading as a function of pressure at the selected composition, and the loading as a function of composition at the selected pressure. The downloads write the grid with the two loadings, the selectivity and the partial fugacities, for one temperature or for all temperatures. For the consensus and the calibrated consensus, the table also has the 16th and 84th percentiles of each loading and of the selectivity. **All workflows** writes one table with every analyzed workflow at every grid point, with its screening result (`retained`), its loadings, its selectivity and the status of each grid point. The part **Selectivity** has two more cross-sections of the selectivity (x1/x2) / (y1/y2): as a function of total pressure at the selected composition, as in the selectivity curves of experimental papers, and as a function of composition at the selected pressure. They show the consensus selectivity with its band, the selected source and the binary data points. The thin lines are the retained workflows. The axes fit the band, so some lines leave the chart. The switch **Consensus band** shows or hides the band in the selectivity charts of the Maps, Diagrams and Consensus views. If the run has more than one temperature, the part **Loadings against temperature** shows the loading at the selected grid point as a function of temperature.

**Diagrams.** The view shows four charts at the selected temperature for the selected workflow, the consensus and a maximum of four workflows that you add:

- The adsorbed-phase mole fraction x1 = q1 / (q1 + q2) as a function of the gas-phase mole fraction y1 at one pressure.
- The selectivity (x1/x2) / (y1/y2) as a function of y1 at one pressure.
- The selectivity as a function of total pressure at one composition.
- The spreading pressure of each pure gas, ψ = ∫ q d ln f, as a function of fugacity. The integral uses the pure-component limit of the selected workflow. Below the first pure-component data point, the isotherm is linear.

Rings show the binary reference loadings near the selected pressure or composition.

In the two selectivity charts, the consensus line is the consensus selectivity. Each workflow gives its own selectivity. Each model takes the median of the selectivities of its retained workflows, and the consensus is the median of these model medians. The medians and percentiles use the logarithm of the selectivity. The grey band is the 16th to 84th percentiles of the model medians. The consensus selectivity is not the selectivity of the consensus loadings: each loading has its own median. If the run has binary data points at this temperature, the charts also show the calibrated selectivity and its band, with the weights of the calibrated consensus.

### Temperature fit

By default, the page fits the pure-component isotherms at each temperature separately, as the command line tool does. The switch **Temperature fit** gives the pure-component fit a temperature term. It needs pure-component isotherms at two temperatures or more for each gas. A workflow with a temperature term also gives results at the temperatures that you write in **Other temperatures**, and at binary data points whose temperature has no pure-component data. Results at a temperature outside the measured range are an extrapolation. On the command line, use `--temperature-fit heat` or `--temperature-fit sites`.

*Heat fit* uses the Clausius-Clapeyron method of HeatFit in AIM (Hassan et al., Comput. Phys. Commun. 319 (2026) 109944, <https://github.com/Chung-Research-Group/AIM>). The method has four steps:

1. Fit the workflow at the reference temperature T ref.
2. For each other temperature, find the factor θ on the fugacity that brings the measured loadings onto the isotherm at T ref.
3. Fit one heat of adsorption ΔH for each gas to θ = exp(−ΔH/R (1/T − 1/T ref)).
4. Fit the workflow again to the data of all temperatures at the scaled fugacities.

The prediction at a temperature T is the prediction of this model at the component fugacities θ1 f1 and θ2 f2. The heat ΔH does not change with loading or temperature. The method does not use the form of the isotherm, so each workflow gets a temperature term. For the ideal adsorbed solution theory and the explicit Langmuir forms, the scaled fugacities give the same result as pure-component isotherms with the scaled affinities. For the other workflows, it is the same assumption: the workflow has no other temperature term.

The default T ref is the lowest temperature that both gases have, as in AIM. Step 3 uses the deviations of θ, and θ is larger at a lower temperature. Thus the low temperatures have the most weight, and ΔH changes with T ref. On the command line, `--equal-temperature-weights` uses ln θ in step 3. Each temperature then has the same weight. A tabulated isotherm cannot use step 4, so the tabulated control keeps the table at T ref.

*Site energies* fits all temperatures of a gas together for the 21 workflows whose pure-component isotherm is a Langmuir or a dual-site Langmuir isotherm. Each affinity is b(T) = b0 exp(−ΔU/(RT)). The saturation capacities do not change with temperature. The fit keeps each capacity between 0.001 and 1000 times the largest loading of the data. The other workflows have no temperature term in this mode. They fit each temperature and give no result at a temperature without pure-component data.

`mixisobench heat` writes the heats without a prediction. The table has ΔH of each gas for each workflow, the RMSE of θ, and θ at each temperature. With `--virial N_A N_B`, it also fits the virial equation of HeatFit, ln f = ln q + (1/T) Σ a_i q^i + Σ b_j q^j, and writes the heat R Σ a_i q^i at nine loadings. Use the virial heat to see if the heat changes with loading.

## Select a workflow without binary data

Agreement between models is not evidence of accuracy. Many models use the ideal-solution assumption, and they can be incorrect together. Pure-component data alone cannot show which retained workflow is the most accurate. Use this procedure:

1. Use the **Screening** view to remove the workflows that fail.
2. Look at the band on the **Overview** and at the spread on the **Consensus** view for your pressures and compositions. If the spread is small, the retained models give the same result. Then use the representative workflow or the consensus surface. If you report an IAST selectivity, give it with the band (**IAST with the band**).
3. If the spread is large, get binary reference loadings at a small number of data points. **Points to measure** gives grid points with a large spread and a table for the results. Include the full range of pressures and compositions that you will use. A ranking at one composition does not always apply at a different composition.
4. Load the completed table as **Binary data** and run again. The **Consensus** view then gives the calibrated consensus, and the **Ranking** view ranks the workflows on these data points.

A process calculation with each candidate workflow is the final test of a selection.

## Definitions

| Term | Definition |
| --- | --- |
| Pure-component fit NRMSE | Root-mean-square deviation between the pure-component data and the workflow with the other gas absent, divided by the largest pure-component loading of that gas. |
| Stability test | The workflow fails at no grid point, and the symmetric part of the Jacobian matrix J_ij = ∂q_i/∂ln f_j has no negative eigenvalue. The page calculates the matrix by central differences at every second grid point. |
| Symmetry test | J12 = J21, as the Gibbs adsorption equation requires. A workflow is **Not symmetric** at a grid point if \|J12 − J21\| is more than 0.1% of the largest element of the Jacobian matrix. |
| Retained | The workflow passes screening, or you included it by hand. The retained workflows enter the consensus, except `Wilkins_selected` and, by default, the composed workflows. |
| Composed workflow | A workflow from **Compose a workflow**. It does not enter the consensus unless you switch on **Composed workflows enter the consensus** in **Limits**. It then enters the median of the model of its mixture model. |
| Outside pure-component range | The prediction uses a pure-component fugacity outside the measured range of that gas. |
| Consensus | Median over models of the median over the retained workflows of each model. Each model has the same weight. Agreement between models is not evidence of accuracy. |
| Band | The 16th to 84th percentiles of the model medians. For the selectivity, the percentiles use the logarithm of the selectivity. |
| Spread | Half the difference between the 84th and the 16th percentile of the model medians, in percent of the consensus loading, averaged over the two gases. |
| Distance to consensus | Mean over the grid of the two component deviations from the consensus surface, in percent of the consensus loading. |
| Representative workflow | The retained workflow nearest to the consensus surface, among the workflows that give a value at 95% of the grid points or more. |
| Points to measure | Grid points where the retained models differ most. |
| Validation error | Each binary data point in turn is left out of the calibration, and the weights from the other data points predict it. The validation error is the mean absolute percentage error of these predictions. It tests the calibrated consensus. |
| MAPE | Mean absolute percentage error of the two gases on the common binary data points. |

## Limits

- The workbench calculates binary mixtures.
- The heat fit uses one heat of adsorption for each gas. It does not change with loading or temperature.
- With the site energies, only the Langmuir and dual-site Langmuir workflows have a temperature term. The other workflows then give results only at the temperatures of the pure-component data.
- Gas-phase fugacities are ideal: f1 = y1 P and f2 = (1 − y1) P.
- The grid has a maximum of 41 pressures and 41 compositions, and up to 8 more compositions from the binary data points and the list.
- The EES and generalized Langmuir workflows use component 1 and component 2 differently. Their predictions change if you exchange the two pure-component files.

## Use the driver from Python

The page calls the class `Session` in `mixture_isotherms.web`. You can use the same class in a script or a notebook. Run the code from the repository root:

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

`analyze` fits the workflows and calculates the loadings on a grid of pressures and compositions. `report` screens the workflows with the stability test and gives the consensus and the representative workflow. `surface_csv` gives the grid of one workflow as CSV text. `report["iast"]` compares each IAST workflow with the consensus band of the selectivity, and `iast_band_csv` gives this comparison at each grid point as CSV text.

A composed workflow and the symmetry test are also available from Python:

```python
entry = session.compose("IAST", "DSL", "L", "free")     # the catalogue entry of C-IAST-DSL-L-free
session.analyze(["IAST_DSL", entry["workflow"], "LRC_free"], 300.0,
                pressures=np.geomspace(0.05, 5.0, 9), y1=np.linspace(0.1, 0.9, 9))
report = session.report(gibbs_check=True)               # LRC_free fails the symmetry test on these data
```

## Change the app

The workbench is a React project in `workbench/`. Node.js 22 is necessary to change the workbench. It is not necessary to use the workbench. The [workbench source README](../../workbench/README.md) gives the folders of the source, how the page loads the Python package, the development server and the build.
