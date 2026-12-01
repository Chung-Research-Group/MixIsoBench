// Explanations for the Screen, Surface and Diagrams views: key: [title, text]. An entry here replaces the entry with the same key in glossary.js.
export default {
  limit: ["NRMSE limit", "The larger of factor × best NRMSE and floor. The best NRMSE is the smallest value of the workflows that fit an equation to the pure data. A workflow with a larger mean pure-fit NRMSE is excluded. To change the factor or the floor, open Limits on the Screen view."],
  outside: ["Outside pure range", "The prediction uses a pure fugacity outside the measured range of that gas. The Screen view shows the number of these grid states when All columns is on."],
  heat: ["ΔH", "The heat of adsorption of each gas from the heat fit, negative for an exothermic adsorption. It does not change with loading or temperature. Workflows with different pure isotherms give slightly different values. The Screen view shows the values when All columns is on."],
  energy: ["ΔU", "The energy of each site in b(T) = b0 exp(−ΔU/RT), from the fit of the pure isotherms of all temperatures. Two values for a gas are the two sites of a dual-site Langmuir isotherm. The Screen view shows the values when All columns is on."],
};
