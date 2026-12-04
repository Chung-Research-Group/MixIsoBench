"""Langmuir-type forms, a model family of the registry. Each module here trains workflows of this family. The module
cohort trains 30 explicit workflows of five families. Most of them are Langmuir-type forms, thus cohort is here.
Its equations and pure-component fits are in core._cohort_equations and core._cohort_fit. Three modules also train one
workflow of another family: heterogeneous (HIAS_binomial), jovanovic_mixture (Jovanovic_multilayer) and
multiregion (MR_MSL). The workflows DSL_free_aligned and DSL_free_crossed use core.models.
"""
