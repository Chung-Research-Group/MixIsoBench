# Composed workflows and the symmetry test

## Composed workflows

A composed workflow has three parts: a mixture rule, a pure isotherm for each gas and a fit. The two gases can have different pure isotherms. For example, IAST with a dual-site Langmuir fit of CO2 and a Langmuir fit of N2 is the IAST calculation of Nguyen et al. (2022) for CALF-20.

The ID of a composed workflow has five parts. A hyphen separates the parts:

```
C-<rule>-<pure isotherm of gas 1>-<pure isotherm of gas 2>-<fit>
```

Use the ID in the workbench, in `mixisobench predict --workflow`, or in `Session.analyze` and `Session.evaluate`. A combination that is a registered workflow becomes the registered ID. For example, `C-IAST-DSL-DSL-free` becomes `IAST_DSL`.

### Pure isotherms

| Key | Pure isotherm | Fit |
| --- | --- | --- |
| `L` | Langmuir | The same fit as `IAST_L` |
| `DSL` | Dual-site Langmuir | The same fit as `IAST_DSL` |
| `S` | Sips | The same fit as `IAST_S` |
| `T` | Toth | The same fit as `IAST_T` |
| `tab` | Tabulated pure data | The same table as `IAST_tabulated` (IAST only) |

### Rules and fits

| Rule | Pure isotherms | Fits | Registered combinations |
| --- | --- | --- | --- |
| `IAST` | Any two | `free` | Two equal pure isotherms: `IAST_L`, `IAST_DSL`, `IAST_S`, `IAST_T`, `IAST_tabulated` |
| `EXT` | `L` or `S` for each gas | `free`, `consistent` | `EL_free`, `EL_common`, `LRC_free`, `LRC_consistent` |
| `EDSL_aligned`, `EDSL_crossed` | `DSL` for both | `free`, `joint` | All |
| `EDSL_EES` | `DSL` for both | `joint`, `sequential` | All |
| `EDSL_PP`, `EDSL_PN` | `DSL` for both | `sequential` | All |
| `SIAST_aligned`, `SIAST_crossed` | `DSL` for both | `free` | All |

`EXT` is the competitive extension of the Langmuir and Sips isotherms:

q_i = q_si u_i / (1 + u_1 + u_2), with u_i = (b_i f_i)^n_i.

A Langmuir isotherm has n_i = 1. The fit `free` fits each gas alone. The fit `consistent` fits the two gases together with q_s1/n_1 = q_s2/n_2. Then ∂q_1/∂ln f_2 = ∂q_2/∂ln f_1, and the loadings obey the Gibbs adsorption equation. With two Langmuir isotherms this is `EL_common`, and with two Sips isotherms it is `LRC_consistent`.

The fits `joint` and `sequential` are those of the registered EDSL workflows. [Site models](models/site-models.md)

### Composed workflows in the workbench

A composed workflow goes through the screen as the registered workflows do. It does not vote in the consensus unless you switch on **Composed workflows vote in the consensus** in **Limits**. It then votes with the model form of its rule: a composed IAST workflow is part of the IAST form. Thus the composed workflows do not change the consensus of a run unless you include them.

The composed workflows are not in the registry file (`workflows.csv`). The number of workflows and models of the benchmark does not change.

## Symmetry test

The response matrix of a binary model is J_ij = ∂n_i/∂ln f_j. If the loadings come from one spreading pressure or grand potential, the Gibbs adsorption equation makes J symmetric: J_12 = J_21. The screen calculates J by central differences, with a step of 0.001 in ln f, at each second grid node. A workflow fails the test at a node if |J_12 − J_21| is more than 0.1% of the largest |J_ij|.

The eigenvalue test of the screen uses only the symmetric part of J. Thus a workflow with a nonsymmetric J can pass the eigenvalue test.

The symmetry test is off by default, so that the screen result of a run does not change. Switch on **Exclude if the response matrix is not symmetric** in **Limits** to exclude the workflows that fail. From Python, use `Session.report(gibbs_check=True)`.

On the CALF-20 example at 298 K (0.1, 0.5 and 1.0 bar; y1 = 0.15, 0.5 and 0.85), 81 workflows gave the matrix at all nine states. For 59 workflows the largest relative difference was less than 1e-7. For 22 workflows it was more than 0.01. These are some of the 22: `EL_free`, `LRC_free`, `Toth_common_exponent_free_q`, `DSL_free_aligned`, `DSL_free_crossed`, `BET_free` and `DSL_sequential_PP`. All IAST workflows, `EL_common`, `LRC_consistent`, `Toth_consistent`, the SIAST workflows, `HIAS_binomial`, `MR_MSL`, `DSL_common_EES` and `DSL_sequential_EES` passed.

A competitive Langmuir form with two different capacities fails the test: its J_12 and J_21 differ by the ratio of the capacities. The test checks the loadings at the grid nodes only. A workflow that passes can still fail between the nodes or outside the grid.
