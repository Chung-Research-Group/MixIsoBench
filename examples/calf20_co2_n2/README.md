# CALF-20, CO2 and N2: measured data

These tables contain measured adsorption data of CO2 and N2 on structured CALF-20. The source is:

T. T. T. Nguyen, J.-B. Lin, G. K. H. Shimizu, A. Rajendran, "Separation of CO2 and N2 on a hydrophobic metal organic framework CALF-20", Chem. Eng. J. 442 (2022) 136263, <https://doi.org/10.1016/j.cej.2022.136263>, supplementary file `mmc2.xlsx`.

Cite this paper when you use the data. The paper is not open access. Before you publish these tables, make sure that the authors or the publisher permit it.

Component 1 is CO2 and component 2 is N2. The adsorbent is structured CALF-20: CALF-20 crystals with 20 wt% polysulfone binder. All loadings are absolute loadings per kilogram of the structured adsorbent.

## Tables

| File | Contents | Sheet of the source |
| --- | --- | --- |
| `pure_1.csv` | CO2, volumetric, 25, 30, 40, 50, 60, 80 and 100 °C, to 1.14 bar, 468 points | Fig.2b, Fig.2c |
| `pure_2.csv` | N2, volumetric, 25, 30, 40, 60 and 80 °C, to 1.14 bar, 128 points | Fig.2a, Fig.2c |
| `validation.csv` | Seven binary states at 0.97 bar with the loadings of the two gases, from column breakthrough | Fig.7 |
| `validation_22C.csv` | The same states at their measured temperature, 295.15 K | Fig.7 |
| `pure_1_gravimetric.csv` | CO2, gravimetric, 30, 40, 60, 80 and 100 °C, to 6 bar, 80 points | Fig.2b |
| `pure_2_gravimetric.csv` | N2, gravimetric, 30, 50, 60, 80 and 100 °C, to 6 bar, 80 points | Fig.2a |

The two gases share the temperatures 298.15, 303.15, 313.15, 333.15 and 353.15 K in the volumetric tables. The workbench example uses `pure_1.csv`, `pure_2.csv` and `validation.csv`.

`from_supplementary.py` writes all five tables from `mmc2.xlsx`. It changes units and layout only:

- The temperature in K is the temperature label in °C plus 273.15.
- 1 mmol/g is 1 mol/kg.
- The fugacity of a pure gas is its pressure.
- The script leaves out the rows that MixIsoBench cannot read. These are the zero-pressure row of each gravimetric isotherm and four negative N2 loadings at 80 °C below 0.05 bar (−0.0003 to −0.0009 mmol/g).

## Temperature of the binary states

The source gives 22 °C for the breakthrough experiments. It has no pure isotherm at 22 °C. MixIsoBench needs pure isotherms at the temperature of each state. Thus `validation.csv` has the temperature of the nearest pure isotherms, 298.15 K.

This table shows the size of the difference. It compares the single-component breakthrough loadings of the source (22 °C) with its volumetric isotherms.

| Gas | Breakthrough loading compared with the 25 °C isotherm | Effect of 3 K, estimated from the 25 °C and 30 °C isotherms |
| --- | --- | --- |
| CO2 | −1.7% to −3.2% | +3% (+7% at a CO2 mole fraction of 0.05) |
| N2 | −9.3% to +3.4% | +4.5% to +6% |

The two methods agree to approximately 3% for CO2 and 10% for N2. The effect of 3 K is of the same size. Do not use these data to separate workflows whose errors differ by less than these values. The N2 loadings come from desorption experiments and have the larger uncertainty.

`validation_22C.csv` has the states at 295.15 K. Use it with a pure fit that has a temperature term. With the heat fit (`--temperature-fit heat`, or **Pure fit: Heat fit** in the workbench), each workflow gives predictions. With the site energies (`--temperature-fit sites`, or **Site energies**), only the 18 workflows with a Langmuir or dual-site Langmuir pure isotherm give predictions.

The heat fit on these tables, with the reference temperature 25 °C, gives −38.7 to −40.2 kJ/mol for CO2 and −18.1 to −19.3 kJ/mol for N2 in the 40 workflows that run without more inputs. The values change with the reference temperature: −36.8 to −40.2 kJ/mol for CO2 and −18.3 to −20.6 kJ/mol for N2 (three workflows, reference temperatures 25 to 80 °C). The virial fit of the CO2 isotherms (`mixisobench heat --virial 3 2`) gives −35.6 kJ/mol at zero loading and −36.5 to −39.1 kJ/mol at higher loadings. The virial fit of the N2 isotherms is not stable: its heat changes from −30 kJ/mol to positive values in the measured range of loadings.

The N2 isotherms are almost linear to 1.14 bar. Thus the data do not fix the saturation capacity of N2, and the fit at each temperature and the fit with a temperature term give different values. The N2 loading in the mixture changes with this value in the workflows that use it. A ranking that depends on the N2 loading is thus not reliable.

## Use the tables

    mixisobench predict --pure-1 examples/calf20_co2_n2/pure_1.csv --pure-2 examples/calf20_co2_n2/pure_2.csv --states examples/calf20_co2_n2/validation.csv --output predictions.csv --summary scores.csv --comparison common_scores.csv

The workflows of the ideal adsorbed solution theory get the status `extrapolated` at all seven states. CO2 has a much larger spreading pressure than N2 at these states. The theory then needs the pure N2 isotherm at pressures far above the measured range. The command writes these predictions, and the common scores table excludes them.
