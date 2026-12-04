"""Specialist calculators. They are not workflows of the registry, and the workflow ranking does not use them. Each
calculator needs inputs that two pure-component isotherms do not give. The module grant_manes calculates vapour mixtures
with the Grant-Manes adsorption potential. The module okazaki calculates a solvent and water on wet activated
carbon. The module prehydrated_13x gives CO2 on prehydrated zeolite 13X. The module ofast finds the stable phase
of a flexible framework with OFAST. Run grant_manes, okazaki or prehydrated_13x with python -m
mixture_isotherms.calculators.<module>.
"""
