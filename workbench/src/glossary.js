import data from "./glossary-data.js";
import results from "./glossary-results.js";
import shell from "./glossary-shell.js";

// The explanations of the page. A Term shows one entry in a bubble. The Help sheet lists all entries.
// The entries of one area are in glossary-data.js, glossary-results.js and glossary-shell.js.
const BASE = {
  units: ["Units", "Fugacity and pressure in bar, absolute loading in mol/kg, temperature in K. Ideal gas: f1 = y1 P, f2 = (1 − y1) P."],
  workflow: ["Workflow", "A pure-isotherm fit, a mixing rule and, where needed, a binary calibration. Point at a workflow ID in the list to see its model form and fit."],
  example: ["Example data", "The measured example is structured CALF-20 with 20 wt% binder. Pure isotherms: volumetric, 25 to 80 °C. Binary states: column breakthrough at 0.97 bar and about 22 °C. The first example compares them with the 25 °C pure isotherms. The second example keeps 22 °C and uses the heat fit. The synthetic example comes from a two-site Langmuir equation at 300 K."],
  dashed: ["Dashed isotherm", "Only one of the two pure files has this temperature. A run with the pure fit at each temperature does not use it."],
  binary: ["binary", "This workflow fits an interaction parameter to measured binary loadings. Load a Binary calibration table. Its states must not be in the Binary states table."],
  areas: ["Area ratios", "The Chen generalized Langmuir workflows (tag areas) need two area ratios. R1 is the surface area that one adsorbed molecule of gas 1 covers, divided by the area of one vacant site. R2 is the same for gas 2. The ratios have no unit. The page has no values for a gas. Give the values for your adsorbent, or use 1 and 1 for molecules that cover one site each. Source: Hamid et al., AIChE J. 68 (2022) e17663."],
  cli: ["CLI", "This workflow needs an input that the page does not take: a site capacity, a vacancy capacity, dew states or UNIQUAC parameters. Or it gives adsorbed compositions and no loadings. Use the command line tool for it."],
  purefit: ["Pure fit", "Each temperature: a separate fit of the pure isotherms at each temperature. Heat fit: each workflow is fitted at the reference temperature. One heat ΔH for each gas then gives the other temperatures: the fugacity gets the factor θ = exp(−ΔH/R (1/T − 1/T ref)). These are the steps of AIM HeatFit (Hassan et al., Comput. Phys. Commun. 319 (2026) 109944). Site energies: the 18 workflows with a Langmuir or dual-site Langmuir pure isotherm (tag ΔU) fit all temperatures of a gas together, with b(T) = b0 exp(−ΔU/RT) for each site. The other workflows then fit each temperature."],
  tref: ["Reference temperature", "The temperature of the first fit of the heat fit. Default: the lowest temperature that both gases have, as in AIM. The heat comes from a least-squares fit of θ. θ is larger at a lower temperature, so the low temperatures have the most weight, and the heat changes with the reference temperature."],
  othertemps: ["Other temperatures", "Temperatures without pure data. With the heat fit, each workflow gives results there. With the site energies, only the workflows with the tag ΔU do. A temperature outside the measured range is an extrapolation."],
  grid: ["Grid", "The total pressures and compositions of the surfaces. The default pressure range is the range that the two pure isotherms cover at each selected temperature. The grid also gets the pressures of the binary states, if these are six or fewer."],
  nrmse: ["Pure-fit NRMSE", "Root-mean-square deviation between the pure data and the workflow with the other gas absent, divided by the largest pure loading of that gas. At a temperature without pure data, it compares the fit with the pure data of all temperatures."],
  limit: ["NRMSE limit", "The larger of factor × best NRMSE and floor. The best NRMSE is the smallest value of the workflows that fit an equation to the pure data. A workflow with a larger mean pure-fit NRMSE is excluded."],
  screen: ["Screen", "The screen uses the pure data only. It admits a workflow whose calculation fails at no grid state and whose response matrix has no negative eigenvalue. A pure-fit NRMSE limit is available in Limits and is off by default. You can include or exclude a workflow with its check box on the Screen view. A workflow that passes can still be incorrect for the mixture."],
  eigenvalue: ["Negative eigenvalue", "The symmetric part of ∂n_i/∂ln f_j has a negative eigenvalue. Tested by central differences at every second grid node."],
  outside: ["Outside pure range", "The prediction uses a pure fugacity outside the measured range of that gas."],
  passed: ["Temperatures passed", "The number of temperatures at which the workflow passes the screen. A process uses one model in its full temperature range."],
  heat: ["ΔH", "The heat of adsorption of each gas from the heat fit, negative for an exothermic adsorption. It does not change with loading or temperature. Workflows with different pure isotherms give slightly different values."],
  energy: ["ΔU", "The energy of each site in b(T) = b0 exp(−ΔU/RT), from the fit of the pure isotherms of all temperatures. Two values for a gas are the two sites of a dual-site Langmuir isotherm."],
  consensus: ["Consensus", "Median over model forms of the median over the admitted workflows of each form. One vote per form. Agreement between models is not evidence of accuracy."],
  representative: ["Representative", "The admitted workflow nearest to the consensus surface."],
  spread: ["Spread", "Half the difference between the 84th and 16th percentile of the form medians, in percent of the consensus."],
  distance: ["Distance to consensus", "Mean over the grid of the two component deviations from the consensus."],
  measure: ["States to measure", "Grid states where the admitted forms differ most. The map shows them as rings. Fill in q1_ref_mol_kg and q2_ref_mol_kg in the downloaded table and load it as Binary states. Include the pressures and compositions that you will use."],
  ranking: ["Ranking", "MAPE and MAE on the common states: the binary states that every compared workflow predicts inside its pure range. A prediction outside the pure range is an extrapolation and gets no score. A workflow with no binary state inside its pure range is not compared. Its row gives the reason. The rank uses the mean of the two components and needs two compared workflows or more."],
  mape: ["Mean APE", "Mean absolute percentage error of the two gases on the common binary states. The Ranking view explains the common states."],
  maps: ["Maps", "Loading of each gas against total pressure and composition. Click a map to move the cross-sections. The key below the maps explains the marks. In the cross-sections, grey lines are the other admitted workflows."],
  against: ["Against temperature", "Loading at the selected state at each temperature of the run. Grey lines: workflows admitted at every temperature. With the temperature fit off, there is no interpolation between temperatures."],
  composition: ["Adsorbed-phase composition", "x1 = q1 / (q1 + q2) against the gas mole fraction y1. Rings: binary states near this pressure."],
  yextra: ["Also at y1", "Gas mole fractions of gas 1 that the grid must contain, for example 0.15 for a flue gas. The grid also contains the compositions of the binary states if they are 8 or fewer. Then the cross-sections show the values at exactly these compositions."],
  selectivity: ["Selectivity", "(x1/x2) / (y1/y2). The consensus selectivity is the median over model forms of the median selectivity of the admitted workflows of each form. The grey band is the 16th to 84th percentile of the form medians. With binary states, the calibrated selectivity uses the weights of the workflows. Rings: binary states near this pressure or composition."],
  spreading: ["Spreading pressure", "ψ = integral of q d ln f over the pure-component limit of the workflow, linear below the first data point. Ideal adsorbed solution theory needs both pure gases at the same ψ."],
  order: ["Component order", "The EES and generalized Langmuir workflows treat components 1 and 2 differently."],
};

export const GLOSSARY = { ...BASE, ...data, ...results, ...shell };
