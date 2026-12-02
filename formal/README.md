# Formal model cards

This folder holds the assets for a Lean library of the mixture models of MixIsoBench. Each model of MixIsoBench has one card. A card gives the data that you need to state the model and its properties in Lean. This folder does not contain Lean code.

## Contents

```text
formal/
├── README.md                       this file
├── index.csv                       one line for each card
├── models/<id>.json                one card for each model (written by the tool, do not edit)
├── statements/<id>.json            formal statements, written by hand
└── schema/model-card.schema.json   structure of a card (JSON Schema)
```

| File | Purpose |
| --- | --- |
| [`tools/build_formal_cards.py`](../tools/build_formal_cards.py) | Writes the cards and `index.csv` from the workflow table, the code and the statement files. |
| [`tests/test_formal_cards.py`](../tests/test_formal_cards.py) | Makes sure that each model has one card, that the cards are current and that the statement files are valid. |
| [`tests/test_formal_statements.py`](../tests/test_formal_statements.py) | Compares each statement with the code and checks each property claim numerically. |

## Contents of a card

| Field | Content |
| --- | --- |
| `id`, `name`, `family` | Slug, model form and family from the [workflow CSV](../src/mixture_isotherms/data/workflows.csv). |
| `lean_module` | Proposed Lean module name, `MixIsoBench.<Family>.<Model>`. |
| `first_source`, `sources` | First paper of the model and all source URLs of its workflows. |
| `ingredients` | Non-ideal mixing, surface heterogeneity and size effect over the workflows. |
| `workflows` | Each workflow: pure input, fit rule, site assignment, inputs, the modules that its code can reach and its fit constraints. |
| `implementation` | Each module: file, docstring, functions and classes with line numbers, and the equation numbers and DOIs of the sources that the docstrings name. |
| `tests` | Test functions that name a workflow of the model, and all tests of a file named after a module that owns one of its workflows. |
| `formal` | The statement: symbols, hypotheses, equations, domain, notes and the six properties. |

The tool finds the module that owns a workflow from the `IDS` set of each module. If the `train` function of that module sends the workflow to another module, the tool starts from that branch. From there it follows all package imports, also the imports inside functions. The list can hold modules that a given input does not call, but it does not miss a module that the code can call.

## Conventions

- The two gases have the indices 1 and 2.
- `f_i` is the partial fugacity of gas i in bar. `q_i` is the absolute loading of gas i in mol/kg.
- All quantities are at one temperature. The temperature is not a variable.
- `J_ij = d q_i / d ln f_j` is the Jacobian matrix. `J` and the properties `gibbs_symmetry` and `thermodynamic_stability` apply at `f_1, f_2 > 0`.
- `Phi(ln f_1, ln f_2)` is a potential with `q_i = d Phi / d ln f_i`. If `Phi` exists, `J` is its Hessian.
- Equations are in LaTeX. Derivations and conditions are in plain text.

## Statement status

| Card status | Meaning |
| --- | --- |
| `pending` | No statement. The card gives the code, the documentation and the sources. |
| `drafted` | A person wrote the statement. The tests compare it with the code. It is not proved. |
| `formalized` | A Lean proof of the statement compiles. No card has this status. |

## Properties

Each card has six properties. Each property has a status.

| Property | Lean name | Content |
| --- | --- | --- |
| `absent_component_limit` | `absent_component_limit` | If `f_j = 0`, then `q_j = 0` and `q_i` is the pure isotherm. |
| `component_order_invariance` | `swap_invariant` | If you exchange the labels and the parameters of the gases, the loadings are exchanged. |
| `identical_gases_limit` | `identical_gases` | Two gases with the same parameters give the pure isotherm at the total fugacity. |
| `nonnegative_loadings` | `loading_nonneg` | The loadings are not negative in the domain. |
| `gibbs_symmetry` | `gibbs_symmetry` | `J_12 = J_21`. |
| `thermodynamic_stability` | `response_psd` | The symmetric part of `J` has no negative eigenvalue. |

| Status | Meaning | Required fields |
| --- | --- | --- |
| `holds` | A derivation is given. | `derivation` |
| `holds_if` | A derivation is given under a condition. | `condition`, `derivation` |
| `fails` | A counterexample is given. | `counterexample` |
| `supported_numerically` | The numerical check passes. No derivation is given. | `note` |
| `unchecked` | No claim. | none |

A counterexample gives the workflow, the parameters in the order of the code, the fugacities in bar and the observation. Its `expected` field gives the loadings `q` and the Jacobian matrix `J` that the test checks. `tests_named_for_property` lists the tests whose names contain a word of the property. Read these tests before you use them as evidence.

## Status of the statements

The table gives the numbers for this version of MixIsoBench.

| Item | Number |
| --- | --- |
| Cards | 64 (114 workflows) |
| Cards with a drafted statement | 13 (50 workflows) |
| Workflows that the statement test evaluates | 19 |
| Cards without a statement | 51 |

The drafted statements are the explicit site models and IAST: extended Langmuir, LRC, competitive Toth, extended BET, dual-site Langmuir, dual-site BET, multisite Langmuir, the size-corrected forms, the LeVan and Vermeulen approximation, SEI, SIAST and IAST. The IAST statement covers the pure isotherms that satisfy its hypotheses H3 and H4. The test checks it with Sips pure isotherms only.

The numerical checks found these results:

- The geometric mean of the size-corrected forms does not satisfy the Gibbs symmetry, and its Jacobian matrix can have a negative eigenvalue.
- The LeVan and Vermeulen approximation can give negative loadings, and a Jacobian matrix with a negative eigenvalue at positive loadings.
- The LRC equation does not reduce to the pure isotherm for identical gases unless the exponent is 1.
- The dual-site Langmuir equation with the crossed pairing does not reduce to the pure isotherm for identical gases.

## Add a statement

1. Read the card in `models/<id>.json`. Read the code at the line numbers and the source papers.
2. Write `statements/<id>.json`. Use the fields of an existing statement. Give a status for each of the six properties.
3. Add a case for the card to `CASES` in `tests/test_formal_statements.py`. Write the mixture equation again from the statement. Do not call the code of the model in the reference equation.
4. If `core/_cohort_equations.py` does not compute the model, give the case a function `predict(workflow, parameters, fugacities)`. This function calls the code of the model with the parameters of the test.
5. Run `python tools/build_formal_cards.py`.
6. Run `pytest tests/test_formal_cards.py tests/test_formal_statements.py`.

If a property claim fails the test, correct the claim. Do not change the test to make it pass.

Run the tool again after you change `workflows.csv`, a model module, a statement file or a test file. A card lists the test functions that name its workflows, so a new test can change a card.

## Proposed Lean layout

```text
lakefile.toml                    Lake project, with Mathlib as a dependency
lean-toolchain                   Lean version of the Mathlib release
MixIsoBench.lean                 imports all modules
MixIsoBench/
├── Basic.lean                   binary state point, loading map, Jacobian matrix, the six properties as Prop
└── <Family>/<Model>.lean        one file for each card, named by lean_module
```

- Write the equations with `Real.log` and `Real.rpow`. Use `Real.rpow` only with a positive base, or state the case of a zero base.
- `deriv` is for functions of one variable. For the partial derivatives in `(ln f_1, ln f_2)`, use `fderiv` or `lineDeriv`.
- State `gibbs_symmetry` with a potential `Phi` and `q_i = d Phi / d ln f_i`. The symmetry then follows from the symmetry of second derivatives (`second_derivative_symmetric`, or `ContDiffAt.isSymmSndFDerivAt` for a `C^2` potential).
- State `response_psd` as `ConvexOn ℝ s Phi` where a potential exists. Mathlib gives the second-derivative test for one variable (`convexOn_of_deriv2_nonneg`), so a proof in two variables goes through the restriction to lines.
- Where no potential exists, state `response_psd` for the symmetric part: `∀ v, 0 ≤ v ⬝ᵥ (J *ᵥ v)`. `Matrix.PosSemidef` also requires a Hermitian matrix.
- Give each theorem the `lean_name` of the property. Put a `holds_if` condition into the hypotheses of the theorem.
- A `fails` claim needs a counterexample in Lean. You can use the parameters and the state of the card.

This layout is a proposal. Nobody has compiled Lean code for it.
