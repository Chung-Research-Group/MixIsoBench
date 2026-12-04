# Composed workflows and the symmetry test

This guide shows how to make a workflow from a mixture model, a pure-component isotherm for each gas and a fitting procedure. It also gives the composed IDs and the symmetry test of composed workflows.

## Composed workflows

A composed workflow has three parts: a mixture model, a pure-component isotherm for each gas and a fitting procedure. The two gases can have different pure-component isotherms. For example, IAST with a dual-site Langmuir fit of CO2 and a Langmuir fit of N2 is the IAST calculation of Nguyen et al. (2022) for CALF-20.

The ID of a composed workflow has five parts. A hyphen separates the parts:

```
C-<mixture model>-<pure-component isotherm of gas 1>-<pure-component isotherm of gas 2>-<fitting procedure>
```

Use the ID in the workbench, in `mixisobench predict --workflow`, or in `Session.analyze` and `Session.evaluate`. A combination that is a workflow of the library becomes the ID of that workflow. For example, `C-IAST-DSL-DSL-free` becomes `IAST_DSL`.

### Pure-component isotherms

| Key | Pure-component isotherm | Pure-component fit |
| --- | --- | --- |
| `L` | Langmuir | The same fit as `IAST_L` |
| `DSL` | Dual-site Langmuir | The same fit as `IAST_DSL` |
| `S` | Sips | The same fit as `IAST_S` |
| `T` | Toth | The same fit as `IAST_T` |
| `tab` | Tabulated pure-component data | The same table as `IAST_tabulated` (IAST only) |

### Mixture models and fitting procedures

| Mixture model | Pure-component isotherms | Fitting procedures | Workflows of the library |
| --- | --- | --- | --- |
| `IAST` | Any two | `free` | Two equal pure-component isotherms: `IAST_L`, `IAST_DSL`, `IAST_S`, `IAST_T`, `IAST_tabulated` |
| `EXT` | `L` or `S` for each gas | `free`, `consistent` | `EL_free`, `EL_common`, `LRC_free`, `LRC_consistent` |
| `EDSL_aligned`, `EDSL_crossed` | `DSL` for both | `free`, `joint` | All |
| `EDSL_EES` | `DSL` for both | `joint`, `sequential` | All |
| `EDSL_PP`, `EDSL_PN` | `DSL` for both | `sequential` | All |
| `SIAST_aligned`, `SIAST_crossed` | `DSL` for both | `free` | All |

`EXT` is the competitive extension of the Langmuir and Sips isotherms:

q_i = q_si u_i / (1 + u_1 + u_2), with u_i = (b_i f_i)^n_i.

A Langmuir isotherm has n_i = 1. The fitting procedure `free` fits each gas alone. The fitting procedure `consistent` fits the two gases together with q_s1/n_1 = q_s2/n_2. Then ∂q_1/∂ln f_2 = ∂q_2/∂ln f_1, and the loadings obey the Gibbs adsorption equation. With two Langmuir isotherms this is `EL_common`, and with two Sips isotherms it is `LRC_consistent`.

The fitting procedures `joint` and `sequential` are those of the EDSL workflows of the library. [Site models](../models/site-models.md)

### Composed workflows in the workbench

Screening tests a composed workflow as it tests the workflows of the library. It does not enter the consensus unless you switch on **Composed workflows enter the consensus** in **Limits**. It then enters the median of the model of its mixture model: a composed IAST workflow is part of the IAST model. Thus the composed workflows do not change the consensus of a run unless you include them.

The composed workflows are not in the library file (`workflows.csv`). They do not change the number of workflows and models of the library.

## Symmetry test

The symmetry test checks each workflow, composed or from the library, for the symmetric Jacobian matrix that the Gibbs adsorption equation requires. Screening reports the result for every workflow. The test excludes a workflow only when you switch it on. The mixture model `IAST`, and the mixture model `EXT` with the fitting procedure `consistent`, give composed workflows that pass the test. [Thermodynamic consistency of mixture models](thermodynamic-consistency.md) gives the background, the three consistency conditions and the results on three data sets.
