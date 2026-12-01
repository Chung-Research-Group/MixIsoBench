<h1><img src="docs/assets/mixisobench-logo.png" alt="MixIsoBench" width="430"></h1>

Predict binary adsorption from two pure isotherms. Add independent mixture measurements or simulation results to see which models predict each component accurately over your operating range.

## Models

The catalogue contains **97 workflows for 55 models in eight families**. Each workflow specifies its pure inputs, mixing rule and any independent measurements it requires. [Workflows and original papers](docs/workflows.md) · [Literature survey](docs/literature/README.md) · [Workflow CSV](src/mixture_isotherms/data/workflows.csv)

<!-- model-index:start -->
![Eight approaches to mixture adsorption, in the order of the first registered model: competition for sites (1931), adsorbed solutions (1965), pure-gas pressures at equal uptake (1965), lattice occupancy (1973), successive layers (1978), unequal molecular footprints (1981), a mobile two-dimensional fluid (1991) and local composition (2022).](docs/assets/model-families.svg)

| Family | First model | Mixture equilibrium from | Models | Workflows | Examples |
| --- | --- | --- | ---: | ---: | --- |
| [Langmuir-type forms](docs/workflows.md#langmuir-type-forms) | Markham & Benton (1931) | An explicit equation for competition on sites | 9 | 16 | Extended Langmuir, competitive Toth, dual-site Langmuir |
| [Adsorbed solution theories](docs/workflows.md#adsorbed-solution-theories) | Myers & Prausnitz (1965) | Pure reference states at the spreading pressure of the mixture | 18 | 35 | IAST, explicit IAST, RAST, segregated IAST |
| [Equal-loading correlations](docs/workflows.md#equal-loading-correlations) | Cook & Basmadjian (1965) | Pure gas pressures at equal uptake | 3 | 3 | Cook–Basmadjian, Kidnay–Myers, Masukawa–Kobayashi |
| [Lattice and exchange models](docs/workflows.md#lattice-and-exchange-models) | Lee (1973) | A lattice or a solution with vacancies | 11 | 14 | Vacancy solution theory, multisite Langmuir, statistical cage models |
| [Multilayer forms](docs/workflows.md#multilayer-forms) | Jaroniec (1978) | Successive layers | 6 | 13 | Extended BET, generalized BET, extended Hüttig |
| [Size-corrected explicit forms](docs/workflows.md#size-corrected-explicit-forms) | LeVan & Vermeulen (1981) | An explicit equation with a correction for unequal capacities | 4 | 7 | LeVan–Vermeulen, segregated explicit isotherm |
| [Surface equations of state](docs/workflows.md#surface-equations-of-state) | Nitta et al. (1991) | An equation of state for a mobile two-dimensional adsorbed phase | 3 | 7 | Two-dimensional van der Waals, ZGR, PR; scaled-particle hard discs |
| [Thermodynamic Langmuir models](docs/workflows.md#thermodynamic-langmuir-models) | Hamid et al. (2022) | A Langmuir equilibrium with activity coefficients for the adsorbates and the vacant sites | 1 | 2 | Generalized Langmuir |

Three ingredients occur in more than one family: non-ideal mixing (35 workflows), surface heterogeneity (22) and a size effect (23). [Attributes](docs/workflows.md#attributes-across-families)
<!-- model-index:end -->

## Run a comparison

Select `Wilkins_selected` (workflow 67) to fit the pure isotherms and predict mixture loadings. With several possible site assignments the workbench shows their loading ranges. Independent mixture data can select a pairing. [Run the F-200 CO₂/H₂O example](examples/wilkins/f200/README.md) · [Selection criteria and inputs](docs/models/wilkins.md)

For [RAST–Margules](docs/models/rast-margules.md), select 55 or 62 for fitted spreading-pressure damping, 68 or 69 for composition-only activities, or 70 to determine damping from the pure saturation capacities. All five compare both gas loadings at conditions held out from binary calibration.

```sh
python -m pip install .
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed --output predictions.csv --comparison comparison.csv
```

Use `--workflow all` to select the catalogue. Supply independent binary observations when a model needs calibration. The comparison reports loading errors on shared evaluation conditions. With pure data alone you can compare predictions and identify extrapolation. [Input files and units](examples/synthetic/README.md) · [AIF input files](docs/workbench.md#aif-files) · [Temperature fit and heat of adsorption](docs/workbench.md#temperature-fit) · [Measured CALF-20 example](examples/calf20_co2_n2/README.md)

The package also includes three specialist calculators: [Grant–Manes for mixed vapours](docs/models/grant-manes.md), [Okazaki for wet activated carbon](docs/models/wet-carbon.md) and [CO₂ uptake on prehydrated 13X](docs/prehydrated-13x.md). Their guides give the additional measurements and input units.

## Use a browser app

```sh
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it. The page runs this package in your browser, so your data stay on your computer. Load two pure isotherms and select workflows. The page draws the loading surfaces, screens the workflows, shows where the model forms disagree and ranks the workflows against binary reference loadings. [Workbench guide](docs/workbench.md) · [Streamlit app](app/README.md)

## License

MixIsoBench has the [MIT License](LICENSE). The example data have their own sources and conditions; see the guide of each example. The browser app contains third-party software; see [its licences](src/mixture_isotherms/app/licenses/README.txt).
