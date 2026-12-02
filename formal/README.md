# Formal model cards

This folder holds the assets for a Lean library of the mixture models of MixIsoBench. Each model of the registry has one card. A card gives the data that you need to state the model and its properties in Lean. This folder does not contain Lean code.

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
| [`tools/build_formal_cards.py`](../tools/build_formal_cards.py) | Writes the cards and `index.csv` from the registry, the code and the statement files. |
| [`tests/test_formal_cards.py`](../tests/test_formal_cards.py) | Makes sure that each model has one card, that the cards are current and that the statement files are valid. |
| [`tests/test_formal_statements.py`](../tests/test_formal_statements.py) | Compares each statement with the code and checks each property claim numerically. |

## Contents of a card

| Field | Content |
| --- | --- |
| `id`, `name`, `family` | Slug, model form and family from the [workflow CSV](../src/mixture_isotherms/data/workflows.csv). |
| `lean_module` | Proposed Lean module name, `MixIsoBench.<Family>.<Model>`. |
| `first_source`, `sources` | First paper of the model and all source URLs of its workflows. |
| `ingredients` | Non-ideal mixing, surface heterogeneity and size effect over the workflows. |
| `workflows` | Each workflow: pure input, fit rule, site assignment, inputs, the modules that compute it and its fit constraints. |
| `implementation` | Each module: file, docstring, functions and classes with line numbers, and the equation numbers of the sources that the docstrings name. |
| `tests` | Test files that name a workflow of the model, or that have the name of one of its modules. |
| `formal` | The statement: symbols, hypotheses, equations, domain, notes and the six properties. |

The tool finds the modules of a workflow from the `IDS` set of each module. If the `train` function of the module sends the workflow to another module, the tool follows that branch. Otherwise the card lists the package modules that the module imports.

## Conventions

- The two gases have the indices 1 and 2.
- `f_i` is the partial fugacity of gas i in bar. `q_i` is the absolute loading of gas i in mol/kg.
- All quantities are at one temperature. The temperature is not a variable.
- `J_ij = d q_i / d ln f_j` is the response matrix.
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

A counterexample gives the workflow, the parameters in the order of the code, the fugacities in bar and the observation. `tests_named_for_property` lists the tests whose names contain a word of the property. Read these tests before you use them as evidence.

## Status of the statements

The table gives the numbers for this version of the registry.

| Item | Number |
| --- | --- |
| Cards | 64 (114 workflows) |
| Cards with a drafted statement | 13 (50 workflows) |
| Cards without a statement | 51 |

The drafted statements are the explicit site models and IAST: extended Langmuir, LRC, competitive Toth, extended BET, dual-site Langmuir, dual-site BET, multisite Langmuir, the size-corrected forms, the LeVan and Vermeulen approximation, SEI, SIAST and IAST. The IAST statement covers all pure isotherms. The test checks it with Sips pure isotherms only.

The numerical checks found these results:

- The geometric mean of the size-corrected forms does not satisfy the Gibbs symmetry.
- The LeVan and Vermeulen approximation can give negative loadings and a response matrix with a negative eigenvalue.
- The LRC equation does not reduce to the pure isotherm for identical gases unless the exponent is 1.
- The dual-site Langmuir equation with the crossed pairing does not reduce to the pure isotherm for identical gases.

## Add a statement

1. Read the card in `models/<id>.json`. Read the code at the line numbers and the source papers.
2. Write `statements/<id>.json`. Use the fields of an existing statement. Give a status for each of the six properties.
3. Add a case for the card to `CASES` in `tests/test_formal_statements.py`. Write the mixture equation again from the statement. Do not call the code of the model.
4. Run `python tools/build_formal_cards.py`.
5. Run `pytest tests/test_formal_cards.py tests/test_formal_statements.py`.

If a property claim fails the test, correct the claim. Do not change the test to make it pass.

## Proposed Lean layout

```text
MixIsoBench/
├── Basic.lean                  binary state, loading map, response matrix, the six properties as Prop
└── <Family>/<Model>.lean        one file for each card, named by lean_module
```

- Use `Real.log`, `Real.rpow` and `deriv` from Mathlib for the equations.
- State `gibbs_symmetry` with a potential `Phi` and `q_i = d Phi / d ln f_i`. Then the symmetry follows from the symmetry of second derivatives.
- State `response_psd` as convexity of `Phi` in `(ln f_1, ln f_2)` where a potential exists.
- Give each theorem the `lean_name` of the property. Put a `holds_if` condition into the hypotheses of the theorem.
- A `fails` claim needs a counterexample in Lean. You can use the parameters and the state of the card.

This layout is a proposal. Nobody has compiled Lean code for it.
