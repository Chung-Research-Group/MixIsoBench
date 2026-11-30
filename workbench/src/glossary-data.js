// Explanations for the Data view: key: [title, text]. An entry here replaces the entry with the same key in glossary.js.
export default {
  dashed: ["Dashed isotherm", "Only one of the two pure files has this temperature. A run with the temperature fit off does not use it."],
  purefit: ["Temperature fit", "Off: a separate fit of the pure isotherms at each temperature. On: the pure fit has a temperature term. Each gas needs pure isotherms at two temperatures or more. Heat fit: each workflow is fitted at the reference temperature. One heat ΔH for each gas then gives the other temperatures: the fugacity gets the factor θ = exp(−ΔH/R (1/T − 1/T ref)). These are the steps of AIM HeatFit (Hassan et al., Comput. Phys. Commun. 319 (2026) 109944). Site energies: the 18 workflows with a Langmuir or dual-site Langmuir pure isotherm (tag ΔU) fit all temperatures of a gas together, with b(T) = b0 exp(−ΔU/RT) for each site. The other workflows then fit each temperature."],
};
