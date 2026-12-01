"""Adsorbed solution theories, a model family of the registry. Each module here trains workflows of this family or
holds their equations. The module literature sends 15 published workflows to the modules that calculate them. Ten
of these workflows are adsorbed solution theories. Four modules also train workflows of other families: activity
(Chen_gL, Chen_gL_predictive), dubinin_mixture (ICA_DA), franses (Franses_SPT) and literature (MREL, MR_MSL,
VSM_aNRTL, CAMT_GM, CAMT_AM). The workflows IAST_L, IAST_DSL, IAST_T and IAST_T_generalized use core.models. The
workflows IAST_S, SIAST_DSL_aligned and SIAST_DSL_crossed are in langmuir.cohort.
"""
