<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/mixisobench-logo-dark.svg">
    <img src="docs/assets/mixisobench-logo.svg" alt="MixIsoBench" width="430">
  </picture>
</h1>

Predict binary adsorption from two pure isotherms. Add independent mixture measurements or simulation results to see which models predict each component accurately over your operating range.

## Models

The catalogue contains **60 workflows covering 25 model forms in six families**. Each workflow specifies its pure inputs, mixing rule and any independent measurements it requires. [Workflows and original papers](docs/workflows.md) · [Literature coverage and unimplemented formulations](docs/literature-coverage.md) · [Workflow CSV](src/mixture_isotherms/data/workflows.csv)

<!-- model-index:start -->
![Six views of an adsorbed mixture: competition for sites, unequal molecular footprints, occupation of a lattice, growth of successive layers, mixing in an adsorbed solution, and the neighbours around an adsorbed molecule.](docs/assets/model-families.svg)

| Model family | Models and formulation years | Workflows |
| --- | --- | ---: |
| [Langmuir-type forms](docs/workflows.md#langmuir-type-forms) | [1931 Extended Langmuir](https://doi.org/10.1021/ja01353a013), [1971 Loading-ratio correlation (LRC)](https://books.google.com/books?id=B0VHAQAAIAAJ&pg=PA75), [1976 Competitive Toth](https://doi.org/10.1007/BF01753693), [1990 Heterogeneous extended Langmuir (AHEL, uniform energies)](https://doi.org/10.1021/la00093a022), [1996 Extended dual-site Langmuir (EDSL)](https://doi.org/10.1021/ie950291y), [2001 Multiregion extended Langmuir (MREL)](https://doi.org/10.1006/jcis.2001.7563) | 13 |
| [Size-corrected explicit forms](docs/workflows.md#size-corrected-explicit-forms) | [1981 LeVan–Vermeulen approximation](https://doi.org/10.1021/j150622a009), [2018 Size-corrected extended Langmuir](https://doi.org/10.1007/s10450-018-9962-1), [2021 Size-corrected extended Langmuir (geometric mean)](https://doi.org/10.1021/acs.iecr.1c01657), [2023 Segregated explicit isotherm (SEI)](https://doi.org/10.1080/00268976.2023.2183721) | 7 |
| [Lattice and exchange models](docs/workflows.md#lattice-and-exchange-models) | [1980 Vacancy solution theory (VST), Wilson](https://doi.org/10.1002/aic.690260113), [1984 Multisite Langmuir](https://doi.org/10.1252/jcej.17.39), [1985 VST, Flory–Huggins](https://doi.org/10.1002/aic.690310214), [2003 Multiregion multisite Langmuir (MR-MSL)](https://doi.org/10.1021/la020838v), [2020 Co-adsorption mean-field theory (CAMT)](https://doi.org/10.1039/C9SC03008E), [2024 Vacancy solution with adsorption NRTL (VSM–aNRTL)](https://doi.org/10.1016/j.seppur.2024.127000) | 8 |
| [Multilayer forms](docs/workflows.md#multilayer-forms) | [2003 Extended single-site BET](https://doi.org/10.1016/S0021-9797(03)00332-1), [2024 Generalized BET (gBET)](https://doi.org/10.1021/acs.iecr.4c00666), [2025 Extended dual-site BET (DSBET)](https://doi.org/10.1021/acs.iecr.5c02627) | 8 |
| [Adsorbed solution theories](docs/workflows.md#adsorbed-solution-theories) | [1965 Ideal adsorbed solution theory (IAST)](https://doi.org/10.1002/aic.690110125), [1986 RAST (Talu SPD)](https://doi.org/10.1002/aic.690320805), [1988 Heterogeneous ideal adsorbed solution (HIAS)](https://doi.org/10.1002/aic.690340306), [1988 Real adsorbed solution theory (RAST), damped Wilson](https://doi.org/10.1002/aic.690341114), [2001 RAST (Siperstein–Myers ABC)](https://doi.org/10.1002/aic.690470520), [2005 Virial excess mixing coefficient model (VEMC)](https://doi.org/10.1021/ie049110v), [2010 RAST (UNIQUAC)](https://doi.org/10.1002/aic.12220), [2010 RAST (ordinary NRTL)](https://doi.org/10.1002/aic.12220), [2013 Segregated IAST (SIAST)](https://doi.org/10.1002/aic.14058), [2020 Adsorbed solution theory (AST-aNRTL)](https://doi.org/10.1002/aic.16243), [2021 RAST (damped van Laar)](https://doi.org/10.1007/s10450-021-00324-w), [2022 RAST (modified NRTL)](https://doi.org/10.1021/acs.langmuir.2c01491), [2023 RAST (spreading-pressure-dependent aNRTL)](https://doi.org/10.1007/s10450-023-00414-x) | 22 |
| [Local-composition models](docs/workflows.md#local-composition-models) | [2022 Generalized Langmuir (gL)](https://doi.org/10.1002/aic.17663) | 2 |
<!-- model-index:end -->

The CO₂/CH₄ paper compares 51 workflows over the full grid and at column step ends. Some models require other inputs. Generalized BET uses first-layer parameters and a vapor–liquid dew point at the gas composition. SPD-aNRTL RAST uses an independent reference vacancy capacity. Talu SPD predicts composition on a calibrated isobar. [Paper benchmark](docs/paper-benchmark.md)

## Run a comparison

```sh
python -m pip install .
mixisobench predict --pure-1 examples/synthetic/pure_1.csv --pure-2 examples/synthetic/pure_2.csv --states examples/synthetic/validation.csv --workflow IAST_L --workflow DSL_free_aligned --workflow DSL_free_crossed --output predictions.csv --comparison comparison.csv
```

Use `--workflow all` to select the catalogue. Supply independent binary observations when a model needs calibration. The comparison reports loading errors on shared evaluation conditions. With pure data alone you can compare predictions and identify extrapolation. [Input files and units](examples/synthetic/README.md) · [Local browser app](app/README.md)

The pure and mixture tables can also be Adsorption Information Files (AIF). With `--temperature-fit heat`, each workflow is fitted at a reference temperature, and one heat of adsorption for each gas gives the other temperatures. These are the steps of HeatFit in [AIM](https://github.com/Chung-Research-Group/AIM). Each workflow then also predicts at a temperature without pure data. `mixisobench heat` writes the heat of each gas. `examples/calf20_co2_n2` has measured CO₂ and N₂ data for CALF-20. [Options of the pure fit](docs/workbench.md#views) · [Measured example](examples/calf20_co2_n2/README.md)

## Use the workbench

The workbench is a browser app for the same calculations. Load two pure isotherms, select workflows and it draws the loading surface of each gas over pressure and composition. It also screens the workflows, shows where the model forms disagree and, if you load binary reference loadings, ranks the workflows.

```sh
mixisobench app
```

The command writes `mixisobench-workbench.html` and opens it. The page runs this package in the browser with [Pyodide](https://pyodide.org), so your data stay on your computer. It needs network access to load the Python runtime. [Workbench guide](docs/workbench.md)
