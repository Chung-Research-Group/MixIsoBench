import data from "./glossary-data.js";
import results from "./glossary-results.js";
import shell from "./glossary-shell.js";
import consensus from "./terms-consensus.js";
import data2 from "./terms-data.js";
import explore from "./terms-explore.js";
import frame from "./terms-frame.js";
import overview from "./terms-overview.js";
import picker from "./terms-picker.js";
import run from "./terms-run.js";
import start from "./terms-start.js";
import tables from "./terms-tables.js";

// The explanations of the page. A Term shows one entry in a bubble. The Help sheet lists all entries.
// The entries from before the three-step layout are in this file, in glossary-data.js (steps 1 and 2),
// glossary-results.js (the results views) and glossary-shell.js (the Help sheet). Each area of the three-step
// layout has a terms-*.js file. A later file wins over an earlier file for the same key (see PARTS).
const BASE = {
  units: ["Units", "Fugacity and pressure in bar, absolute loading in mol/kg, temperature in K. Ideal gas: f1 = y1 P, f2 = (1 − y1) P."],
  workflow: ["Workflow", "A mixture model with its pure-component fits, its fitting procedure and, where needed, a binary calibration. The workflow list in step 2 (Models) gives the model and the fit of each workflow."],
  example: ["Example data", "The measured example is structured CALF-20 with 20 wt% binder. Pure-component isotherms: volumetric, 25 to 80 °C. Binary data: column breakthrough at 0.97 bar and about 22 °C. The first example compares them with the 25 °C pure-component isotherms. The second example keeps 22 °C and uses the heat fit. The synthetic example comes from a two-site Langmuir equation at 300 K."],
  dashed: ["Dashed isotherm", "Only one of the two pure-component files has this temperature. A run with the temperature fit off does not use it."],
  binary: ["binary", "This workflow fits a binary interaction parameter to measured binary loadings. Load a Binary calibration table in step 1 (Data). Its data points must not be in the Binary data table."],
  areas: ["Area ratios", "The Chen generalized Langmuir workflows (tag areas) need two area ratios. R1 is the surface area that one adsorbed molecule of gas 1 covers, divided by the area of one vacant site. R2 is the same for gas 2. The ratios have no unit. The page has no values for a gas. Give the values for your adsorbent, or use 1 and 1 for molecules that cover one site each. Source: Hamid et al., AIChE J. 68 (2022) e17663."],
  cli: ["CLI", "This workflow needs an input that the page does not take: a site capacity, a vacancy capacity, dew-point data or UNIQUAC parameters. Or it gives adsorbed compositions and no loadings. Use the command line tool for it."],
  purefit: ["Pure-component fit", "Each temperature: a separate fit of the pure-component isotherms at each temperature. Heat fit: each workflow is fitted at the reference temperature. One heat of adsorption ΔH for each gas then gives the other temperatures: the fugacity gets the factor θ = exp(−ΔH/R (1/T − 1/T ref)). These are the steps of AIM HeatFit (Hassan et al., Comput. Phys. Commun. 319 (2026) 109944). Site energies: the 21 workflows with a Langmuir or dual-site Langmuir pure-component isotherm (tag ΔU) fit all temperatures of a gas together, with b(T) = b0 exp(−ΔU/RT) for each site. The other workflows then fit each temperature."],
  tref: ["Reference temperature", "The temperature of the first fit of the heat fit. Default: the lowest temperature that both gases have, as in AIM. The heat comes from a least-squares fit of θ. θ is larger at a lower temperature, so the low temperatures have the most weight, and the heat changes with the reference temperature."],
  othertemps: ["Other temperatures", "Temperatures without pure-component data. With the heat fit, each workflow gives results there. With the site energies, only the workflows with the tag ΔU do. A temperature outside the measured range is an extrapolation."],
  grid: ["Grid", "The total pressures and compositions at which a run calculates the loadings. The default pressure range is the range that the two pure-component isotherms cover at each selected temperature. The grid also gets the pressures of the binary data points, if these are six or fewer."],
  nrmse: ["Pure-component fit NRMSE", "Root-mean-square deviation between the pure-component data and the workflow with the other gas absent, divided by the largest pure-component loading of that gas. At a temperature without pure-component data, it compares the fit with the pure-component data of all temperatures."],
  limit: ["NRMSE limit", "The larger of factor × best NRMSE and floor. The best NRMSE is the smallest value of the workflows that fit an equation to the pure-component data. A workflow with a larger mean NRMSE of the pure-component fit is excluded."],
  screen: ["Screening", "Screening uses the pure-component data only. The stability test retains a workflow whose calculation fails at no grid point, that gives a value at one grid point or more and whose Jacobian matrix has no negative eigenvalue in its symmetric part. A NRMSE of the pure-component fit limit and a symmetry test of the Jacobian matrix are available in Limits and are off by default. You can include or exclude a workflow with its check box on the Screening view. A workflow that passes can still be incorrect for the mixture."],
  eigenvalue: ["Negative eigenvalue", "The symmetric part of the Jacobian matrix ∂q_i/∂ln f_j has a negative eigenvalue. The stability test calculates the matrix by central differences at every second grid point."],
  symmetry: ["Symmetry test", "The Gibbs adsorption equation makes the Jacobian matrix symmetric: ∂q1/∂ln f2 = ∂q2/∂ln f1. The test compares the two at the same grid points as the stability test. A workflow fails at a grid point if they differ by more than 0.1% of the largest element of the matrix. IAST and other models that come from one spreading pressure or grand potential pass. Extended Langmuir forms with unequal saturation capacities of the two gases fail. The test is off by default. Switch it on in Limits on the Screening view to exclude the workflows that fail. How the tests work, in Limits, explains the background."],
  composer: ["Composer", "Choose a mixture model, a pure-component isotherm for each gas and a fitting procedure. IAST takes any two pure-component isotherms, also two different ones. The extended Langmuir and Sips model takes a Langmuir or Sips isotherm for each gas. Its consistent fitting procedure sets q1/n1 = q2/n2, so that the result passes the symmetry test. The site-pairing models take a dual-site Langmuir isotherm for both gases. A combination that is a workflow of the library selects that workflow."],
  composed: ["Composed workflow", "A workflow made with the composer in step 2 (Models). Its ID starts with C-. It passes screening as the other workflows do. It does not enter the consensus unless you switch this on in Limits on the Screening view. It then enters the median of the model of its mixture model."],
  outside: ["Outside pure-component range", "The prediction uses a pure-component fugacity outside the measured range of that gas."],
  passed: ["Temperatures passed", "The number of temperatures at which the workflow passes screening. A process uses one model in its full temperature range."],
  heat: ["ΔH", "The heat of adsorption of each gas from the heat fit, negative for an exothermic adsorption. It does not change with loading or temperature. Workflows with different pure-component isotherms give slightly different values."],
  energy: ["ΔU", "The energy of each site in b(T) = b0 exp(−ΔU/RT), from the fit of the pure-component isotherms of all temperatures. Two values for a gas are the two sites of a dual-site Langmuir isotherm."],
  consensus: ["Consensus", "Median over models of the median over the retained workflows of each model. Each model has the same weight. Agreement between models is not evidence of accuracy."],
  representative: ["Representative", "The retained workflow nearest to the consensus surface."],
  spread: ["Spread", "Half the difference between the 84th and 16th percentile of the model medians, in percent of the consensus."],
  distance: ["Distance to consensus", "Mean over the grid of the two component deviations from the consensus."],
  measure: ["Points to measure", "Grid points where the retained models differ most. The map shows them as rings. Fill in q1_ref_mol_kg and q2_ref_mol_kg in the downloaded table and load it as Binary data in step 1 (Data). Include the pressures and compositions that you will use."],
  ranking: ["Ranking", "MAPE and MAE on the common data points: the binary data points that every compared workflow predicts inside its pure-component range. A prediction outside the pure-component range is an extrapolation and is not in the error. A workflow with no binary data point inside its pure-component range is not compared. Its row gives the reason. The rank uses the mean of the two components and needs two compared workflows or more."],
  mape: ["MAPE", "Mean absolute percentage error of the two gases on the common binary data points. The Ranking view explains the common data points."],
  maps: ["Maps", "Loading of each gas against total pressure and composition. Click a map to move the cross-sections. The key below the maps explains the marks. In the cross-sections, grey lines are the other retained workflows."],
  against: ["Against temperature", "Loading at the selected grid point at each temperature of the run. Grey lines: workflows retained at every temperature. With the temperature fit off, there is no interpolation between temperatures."],
  composition: ["Adsorbed-phase composition", "x1 = q1 / (q1 + q2) against the gas mole fraction y1. Rings: binary data points near this pressure."],
  yextra: ["Also at y1", "Gas mole fractions of gas 1 that the grid must contain, for example 0.15 for a flue gas. The grid also contains the compositions of the binary data points if they are 8 or fewer. Then the cross-sections show the values at exactly these compositions."],
  selectivity: ["Selectivity", "(x1/x2) / (y1/y2). The consensus selectivity is the median over models of the median selectivity of the retained workflows of each model. The grey band is the 16th to 84th percentile of the model medians. With binary data points, the calibrated selectivity uses the weights of the workflows. Rings: binary data points near this pressure or composition."],
  spreading: ["Spreading pressure", "ψ = integral of q d ln f over the pure-component limit of the workflow, linear below the first data point. Ideal adsorbed solution theory needs both pure gases at the same ψ."],
  order: ["Component order", "The EES and generalized Langmuir workflows treat components 1 and 2 differently."],
};

// The files in the order of their priority: [area, entries]. The area is the part of the page that the entries
// are for. The Help sheet uses it to put an entry into a group when the sheet has no place for its key.
const PARTS = [
  ["general", BASE],
  ["general", data],
  ["general", results],
  ["general", shell],
  ["frame", frame],
  ["start", start],
  ["data", data2],
  ["picker", picker],
  ["run", run],
  ["overview", overview],
  ["consensus", consensus],
  ["tables", tables],
  ["explore", explore],
];

export const GLOSSARY = Object.assign({}, ...PARTS.map(([, entries]) => entries));

// The area of the file that gives the entry of each key (the last file that has the key).
export const AREA = {};
for (const [area, entries] of PARTS) for (const key of Object.keys(entries)) AREA[key] = area;
