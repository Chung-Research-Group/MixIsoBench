"""Shared core of MixIsoBench. The entry points and the workflows of many families use this code. The module models
fits the pure-component isotherms. The module _solution solves the ideal and segregated adsorbed solutions. The modules
_cohort_equations and _cohort_fit hold the equations and pure-component fits that many explicit workflows share. The module
temperature fits pure-component isotherms with a temperature term, and heatfit calculates the heat of adsorption. The
module composer builds the composed workflows. The modules aif and model_inputs read the input files. The module
registry reads the workflow registry. The modules comparison, benchmark and _paper_archive compare and rank the
workflows.
"""
