# Multispace adsorption and cavity filling

This note covers two workflows: `MSAM_Jensen` (multispace adsorption model) and `Ustinov_cavity` (heterogeneous zeolite cavity model). The two models represent where the gases adsorb in two different ways.

## Near-wall and outer-space adsorption in noncrystalline pores

In the multispace adsorption model (`MSAM_Jensen`), molecules near the pore wall affect the number and composition of molecules that can occupy the outer space. The two spaces cannot be evaluated as independent Langmuir sites. The earlier `IAST_JS` workflow uses the Jensen–Seaton *pure* isotherm with ordinary IAST for the whole adsorbed phase. [Gusev et al., 1996](https://doi.org/10.1002/aic.690421009) · [Jensen et al., 1997](https://doi.org/10.1021/la951510n)

Supply the near-wall fraction of the adsorbent independently (`wall_fraction` in the temperature-specific model inputs). The authors used mixture information to determine this quantity for BPL carbon. Choosing it with the same binary observations used for scoring would make the comparison a calibration result. The numbered route fits each pure curve at the evaluation temperature. For other temperatures, the [BPL example](../../examples/special/msam/) evaluates the paper's temperature dependence using supplied coefficients. A single pair of isotherms at one temperature cannot identify those coefficients.

## Ordered filling in a zeolite cage

In `Ustinov_cavity`, each pure-component isotherm determines how the free-energy cost of adding another molecule changes with occupancy. For a given total occupancy the model sums over the assignments of the two species to the accessible localization centres. This gives binary mixture weights that can differ from the volume or geometric-mean rules in the Ruthven workflows. [Ustinov, Vashchenko & Polyakov, 2001](https://doi.org/10.1023/A:1009561830576)

Use `--model-inputs` to specify `cage_density_mol_kg`, `max_occupancy` and `free_energy_degree`. The last parameter is the degree of the polynomial fitted to the free energy **per molecule**. Choose and check the fit on the pure-component data. Both gases must support the chosen occupancy range. The single-temperature calculation does not determine heat effects from one pair of curves.

Ustinov and Do later expressed the same filling rule as a recurrence. Summing their equation 7 over all compositions of a cavity containing *n* molecules gives the previous occupancy weight multiplied by the sum of the two gas activities at the *n*th centre. [Ustinov & Do, 2002](https://doi.org/10.1021/la011514u)

The NaX source check uses N₂ and Ar at 160 K, a cage density of 0.59 mol/kg, and the 13 occupancies common to the two digitized curves. Figure 2's apparent component-label transposition was resolved against the two pure-component isotherms (Fig. 1). Using these reported unary free-energy curves, nine recalculated selectivities are within about 3% of the **published model curve** (Fig. 5). Fitting the unary adsorption symbols afresh adds uncertainty because the paper does not tabulate the polynomial coefficients or degree. [Source data and numerical tests](../../tests/test_ustinov_cavity.py)
