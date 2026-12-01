# Solvent and water on activated carbon: input format

This example shows the input file of the wet-carbon calculator (Okazaki, Tamon and Toei). All values in `states.csv` are synthetic. They are the input values of `tests/test_okazaki.py`. They do not describe a real solvent or carbon. Use the file to check the column names, the units and the arithmetic of the calculator.

From the repository root, run

    python -m mixture_isotherms.okazaki --states examples/special/wet_carbon/states.csv --out uptake.csv

The output gives 0.1975 g/g (3.95 mol/kg) solvent and 0.178125 g/g water. Of the solvent, 0.1 g/g is on the dry surface, 0.05 g/g is on the wet surface and 0.0475 g/g is dissolved in the free liquid.

A real prediction needs measured values for each state: the pure solvent isotherm, the solvent isotherm from the liquid, the condensed volume, the wetted area fraction and the vapour–liquid equilibrium. See [solvent and water vapour on activated carbon](../../../docs/models/wet-carbon.md) for the columns and equations.
