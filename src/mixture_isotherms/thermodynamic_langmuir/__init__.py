"""Thermodynamic Langmuir models, a model family of the registry. These models give a Langmuir equilibrium with
activity coefficients for the adsorbates and the vacant sites. The module _generalized_langmuir holds the
generalized Langmuir equations of Chen_gL and Chen_gL_predictive. The module _thermodynamic_langmuir holds the
pure thermodynamic Langmuir isotherm and its aNRTL activity model. The workflows IAST_tL and aNRTL_tL_predictive
use this pure isotherm. The module adsorbed_solution.activity trains all four workflows, and multilayer.gbet uses
the generalized Langmuir monolayer.
"""
