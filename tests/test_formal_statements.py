"""Check the hand-written formal statements in formal/statements against the code.

For each statement, the mixture equation is written again here from the statement (not from the code) and
compared with the code at random states. Each property claim is then checked numerically: a claim that holds
(or holds under its condition) must hold at random states, and a counterexample must show the failure.
A numerical check is evidence for a statement, not a proof. The proofs are the work of the Lean library.
"""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import expit

from mixture_isotherms.core._cohort_equations import evaluate

ROOT = Path(__file__).resolve().parents[1]
STATEMENTS = {p.stem: json.loads(p.read_text(encoding="utf-8"))
              for p in sorted((ROOT / "formal" / "statements").glob("*.json"))}
WIDE = np.array([[1e-9, 1e9], [1e-9, 1e9]])  # no extrapolation flag matters here
STATES = 600     # random states per workflow and claim; the ranges below reach b f = 1e3 and a capacity ratio of 20


def code(workflow, p, f, case=None):
    """Loadings from the code under test. A case can give its own predict(workflow, parameters, fugacities)
    for a model that core/_cohort_equations.py does not compute."""
    if case and "predict" in case:
        return np.asarray(case["predict"](workflow, p, np.asarray(f, float)), float)
    return evaluate(workflow, np.asarray(p, float), np.asarray(f, float), WIDE)[0]


def response(workflow, p, f, case=None, h=1e-5):
    """J_ij = d q_i / d ln f_j by central differences."""
    f = np.asarray(f, float)
    m = np.zeros((2, 2))
    for j in range(2):
        up, dn = f.copy(), f.copy()
        up[j] *= np.exp(h)
        dn[j] *= np.exp(-h)
        m[:, j] = (code(workflow, p, up, case) - code(workflow, p, dn, case)) / (2 * h)
    return m


def logu(rng, lo, hi, size=None):
    return np.exp(rng.uniform(np.log(lo), np.log(hi), size))


# ---------------------------------------------------------------- equations written from the statements
def langmuir(q, b, f):
    return q * b * f / (1 + b * f)


def sips(q, b, s, f):
    z = (b * f) ** s
    return q * z / (1 + z)


def bet(q, b, l, f):
    return q * (l * f / (1 - l * f) + (b - l) * f / (1 + (b - l) * f))


def el_mix(p, f):
    p = np.asarray(p, float)
    return p[:, 0] * p[:, 1] * f / (1 + p[:, 1] @ f)


def lrc_mix(p, f):
    p = np.asarray(p, float)
    z = (p[:, 1] * f) ** p[:, 2]
    return p[:, 0] * z / (1 + z.sum())


def toth_mix(p, f):
    p = np.asarray(p, float)
    t = p[0, 2]
    s = p[:, 1] @ f
    return p[:, 0] * p[:, 1] * f / (1 + s ** t) ** (1 / t)


def bet_mix(q, b, l, f):
    L, M = l @ f, (b - l) @ f
    return q * (l * f / (1 - L) + (b - l) * f / (1 + M))


def sites(p, crossed, width):
    """Per site type k, the (gas, parameter) arrays; crossed exchanges the two terms of gas 2."""
    p = np.asarray(p, float).reshape(2, 2, width)
    if crossed:
        p[1] = p[1, ::-1]
    return [p[:, k, :] for k in range(2)]


def dsl_mix(p, f, crossed=False):
    return sum(el_mix(s, f) for s in sites(p, crossed, 2))


def dbet_mix(p, f, crossed=False):
    return sum(bet_mix(s[:, 0], s[:, 1], s[:, 2], f) for s in sites(p, crossed, 3))


def sized_mix(p, f, order):
    p = np.asarray(p, float)
    qs, u = p[:, 0], p[:, 1] * f
    i = 0 if qs[0] <= qs[1] else 1          # P1: i is the gas with the smaller capacity
    if order == "P2":
        i = 1 - i
    j = 1 - i
    r = qs[j] / qs[i]
    d = (1 + u[j]) ** r + u[i]
    out = np.empty(2)
    out[i] = qs[i] * u[i] / d
    out[j] = qs[j] * u[j] * (1 + u[j]) ** (r - 1) / d
    return out


def lv_mix(p, f):
    p = np.asarray(p, float)
    qs, u = p[:, 0], p[:, 1] * f
    U = u.sum()
    x = u / U
    qbar = x @ qs
    return x * (qs * np.log1p(U) + qbar * (U / (1 + U) - np.log1p(U)))


def iast_langmuir(qs, b, f):
    """IAST for two Langmuir isotherms from the statement equations: psi_i(f0) = q_si ln(1 + b_i f0)."""
    if f[0] == 0 or f[1] == 0:
        return langmuir(qs, b, f)

    def f0(psi):
        return np.expm1(psi / qs) / b

    # At the upper bound every f0_i >= 2 (f_1 + f_2), so the sum is at most 1/2.
    upper = np.max(qs * np.log1p(2 * b * f.sum()))
    psi = brentq(lambda s: np.sum(f / f0(s)) - 1, 1e-14, upper, xtol=1e-15, rtol=1e-15)
    x = f / f0(psi)
    qt = 1 / np.sum(x / langmuir(qs, b, f0(psi)))
    return x * qt


def siast_mix(p, f, crossed=False):
    return sum(iast_langmuir(s[:, 0], s[:, 1], f) for s in sites(p, crossed, 2))


def nitta_pure(M, a, b, f):
    if f == 0:
        return 0.
    theta = brentq(lambda t: t - a * b * f * (1 - t) ** a, 0., 1., xtol=1e-15, rtol=1e-15)
    return M * theta / a


# ---------------------------------------------------------------- residuals of implicit statements
def multisite_residual(p, f, q):
    M, a, b = p[0], np.asarray(p[1:3]), np.asarray(p[3:5])
    theta = a * q / M
    vacant = 1 - theta.sum()
    return theta - a * b * f * vacant ** a


def iast_sips_residual(p, f, q):
    p = np.asarray(p, float)
    qt = q.sum()
    x = q / qt
    f0 = f / x
    psi = p[:, 0] / p[:, 2] * np.log1p((p[:, 1] * f0) ** p[:, 2])
    pure = sips(p[:, 0], p[:, 1], p[:, 2], f0)
    return np.array([psi[0] - psi[1], 1 / qt - np.sum(x / pure)]) * qt


# ---------------------------------------------------------------- parameter generators
def gen_rows(columns):
    def make(rng):
        return np.array([[g(rng) for g in columns] for _ in range(2)])
    return make


Q = lambda r: r.uniform(0.25, 5.)       # noqa: E731
Bf = lambda r: logu(r, 0.05, 50.)       # noqa: E731


def common_q(make, column=0):
    def wrapped(rng):
        p = make(rng)
        p[1, column] = p[0, column]
        return p
    return wrapped


def identical(make):
    def wrapped(rng):
        p = make(rng)
        p[1] = p[0]
        return p
    return wrapped


def lrc_consistent(rng):
    p = gen_rows([Q, Bf, lambda r: r.uniform(0.4, 1.6)])(rng)
    c = rng.uniform(0.5, 4.)
    p[:, 0] = c * p[:, 2]
    return p


def toth_rows(rng):
    p = gen_rows([Q, Bf, lambda r: r.uniform(0.3, 1.)])(rng)
    p[1, 2] = p[0, 2]
    return p


def bet_rows(rng, ordered=False):
    l = rng.uniform(0.001, 0.02, 2)      # l_1 f_1 + l_2 f_2 <= 0.8 for f <= 20 bar
    b = l + logu(rng, 0.05, 5., 2) if ordered else logu(rng, 0.002, 5., 2)
    return np.c_[rng.uniform(0.5, 5., 2), b, l]


def dsl_rows(rng):
    return np.c_[rng.uniform(0.25, 5., 2), logu(rng, 0.5, 50., 2),
                 rng.uniform(0.25, 5., 2), logu(rng, 0.01, 0.5, 2)]


def dsl_common(rng):
    p = dsl_rows(rng)
    p[1, [0, 2]] = p[0, [0, 2]]
    return p


def dbet_rows(rng, common=False, ordered=False):
    p = np.c_[bet_rows(rng, ordered), bet_rows(rng, ordered)]
    if common:
        p[1, [0, 3]] = p[0, [0, 3]]
    return p


def multisite_params(rng):
    return np.r_[rng.uniform(2., 6.), rng.uniform(1., 3., 2), logu(rng, 0.05, 5., 2)]


def multisite_identical(rng):
    p = multisite_params(rng)
    p[2], p[4] = p[1], p[3]
    return p


def fug(rng):
    return logu(rng, 1e-3, 20., 2)


def row_pure(fn):
    return lambda p, i, f: fn(*np.asarray(p, float)[i], f)


def swap_rows(p):
    return np.asarray(p, float)[::-1].copy()


def dsl_pure(p, i, f):
    r = np.asarray(p, float)[i]
    return langmuir(r[0], r[1], f) + langmuir(r[2], r[3], f)


def dbet_pure(p, i, f):
    r = np.asarray(p, float)[i]
    return bet(r[0], r[1], r[2], f) + bet(r[3], r[4], r[5], f)


CASES = {
    "extended-langmuir": dict(
        workflows=["EL_free"], general=gen_rows([Q, Bf]), mixture=lambda w, p, f: el_mix(p, f),
        pure=row_pure(langmuir), identical=identical(gen_rows([Q, Bf])),
        conditioned={"gibbs_symmetry": common_q(gen_rows([Q, Bf])),
                     "thermodynamic_stability": common_q(gen_rows([Q, Bf]))}),
    "loading-ratio-correlation-lrc": dict(
        workflows=["LRC_free"], general=gen_rows([Q, Bf, lambda r: r.uniform(0.4, 1.6)]),
        mixture=lambda w, p, f: lrc_mix(p, f), pure=row_pure(sips),
        identical=identical(gen_rows([Q, Bf, lambda r: r.uniform(0.4, 1.6)])),
        conditioned={"gibbs_symmetry": lrc_consistent, "thermodynamic_stability": lrc_consistent,
                     "identical_gases_limit": identical(gen_rows([Q, Bf, lambda r: 1.]))}),
    "competitive-toth": dict(
        workflows=["Toth_consistent"], general=toth_rows, mixture=lambda w, p, f: toth_mix(p, f),
        pure=lambda p, i, f: p[i, 0] * p[i, 1] * f / (1 + (p[i, 1] * f) ** p[0, 2]) ** (1 / p[0, 2]),
        identical=identical(toth_rows),
        conditioned={"gibbs_symmetry": common_q(toth_rows), "thermodynamic_stability": common_q(toth_rows)}),
    "extended-single-site-bet": dict(
        workflows=["BET_free"], general=bet_rows,
        mixture=lambda w, p, f: bet_mix(p[:, 0], p[:, 1], p[:, 2], f), pure=row_pure(bet),
        identical=identical(bet_rows),
        conditioned={"gibbs_symmetry": common_q(bet_rows), "thermodynamic_stability": common_q(bet_rows)}),
    "extended-dual-site-langmuir-edsl": dict(
        workflows=["DSL_common_aligned", "DSL_common_crossed"], general=dsl_rows,
        mixture=lambda w, p, f: dsl_mix(p, f, crossed=w.endswith("crossed")), pure=dsl_pure,
        identical=identical(dsl_rows), conditioned_workflows=["DSL_common_aligned"],
        conditioned={"gibbs_symmetry": dsl_common, "thermodynamic_stability": dsl_common,
                     "identical_gases_limit": identical(dsl_rows)}),
    "extended-dual-site-bet-dsbet": dict(
        workflows=["DBET_free_aligned", "DBET_free_crossed"], general=dbet_rows,
        mixture=lambda w, p, f: dbet_mix(p, f, crossed=w.endswith("crossed")), pure=dbet_pure,
        identical=identical(dbet_rows), conditioned_workflows=["DBET_free_aligned"],
        conditioned={"gibbs_symmetry": lambda r: dbet_rows(r, common=True),
                     "thermodynamic_stability": lambda r: dbet_rows(r, common=True),
                     "identical_gases_limit": identical(dbet_rows)}),
    "multisite-langmuir": dict(
        workflows=["multisite_Langmuir"], general=multisite_params,
        residual=multisite_residual, pure=lambda p, i, f: nitta_pure(p[0], p[1 + i], p[3 + i], f),
        swap=lambda p: np.asarray(p, float)[[0, 2, 1, 4, 3]], identical=multisite_identical),
    "size-corrected-extended-langmuir": dict(
        workflows=["dsEL_P1", "dsEL_P2", "dsEL_arithmetic"], general=gen_rows([Q, Bf]),
        mixture=lambda w, p, f: ((sized_mix(p, f, "P1") + sized_mix(p, f, "P2")) / 2 if w.endswith("arithmetic")
                                 else sized_mix(p, f, w.split("_")[1])),
        pure=row_pure(langmuir), identical=identical(gen_rows([Q, Bf]))),
    "size-corrected-extended-langmuir-geometric-mean": dict(
        workflows=["dsEL_geometric"], general=gen_rows([Q, Bf]),
        mixture=lambda w, p, f: np.sqrt(sized_mix(p, f, "P1") * sized_mix(p, f, "P2")),
        pure=row_pure(langmuir), identical=identical(gen_rows([Q, Bf]))),
    "levan-vermeulen-approximation": dict(
        workflows=["LV2"], general=gen_rows([Q, Bf]), mixture=lambda w, p, f: lv_mix(p, f),
        pure=row_pure(langmuir), identical=identical(gen_rows([Q, Bf]))),
    "segregated-explicit-isotherm-sei": dict(
        workflows=["SEI_DSL_aligned", "SEI_DSL_crossed"], general=dsl_rows,
        mixture=lambda w, p, f: sum(sized_mix(s, f, "P1") for s in sites(p, w.endswith("crossed"), 2)),
        pure=dsl_pure, identical=identical(dsl_rows), conditioned_workflows=["SEI_DSL_aligned"],
        conditioned={"identical_gases_limit": identical(dsl_rows)}),
    "segregated-iast-siast": dict(
        workflows=["SIAST_DSL_aligned", "SIAST_DSL_crossed"], general=dsl_rows,
        mixture=lambda w, p, f: siast_mix(p, f, crossed=w.endswith("crossed")), pure=dsl_pure,
        identical=identical(dsl_rows), conditioned_workflows=["SIAST_DSL_aligned"],
        conditioned={"identical_gases_limit": identical(dsl_rows)}),
    "ideal-adsorbed-solution-theory-iast": dict(
        workflows=["IAST_S"], general=gen_rows([Q, Bf, lambda r: r.uniform(0.5, 1.5)]),
        residual=iast_sips_residual, pure=row_pure(sips),
        identical=identical(gen_rows([Q, Bf, lambda r: r.uniform(0.5, 1.5)]))),
}


# ---------------------------------------------------------------- property checks: True if the property holds at the state
def absent_ok(case, w, p, f):
    for i in range(2):
        g = np.zeros(2)
        g[i] = f[i]
        q = code(w, p, g, case)
        if abs(q[1 - i]) > 1e-12 or not np.isclose(q[i], case["pure"](p, i, f[i]), rtol=1e-8, atol=1e-12):
            return False
    return True


def order_ok(case, w, p, f):
    swap = case.get("swap", swap_rows)
    return np.allclose(code(w, swap(p), np.asarray(f)[::-1], case), code(w, p, f, case)[::-1], rtol=1e-9, atol=1e-12)


def identical_ok(case, w, p, f):
    q = code(w, p, f, case)
    total = f.sum()
    return (np.isclose(q.sum(), case["pure"](p, 0, total), rtol=1e-7, atol=1e-12)
            and np.allclose(q / q.sum(), f / total, rtol=1e-7, atol=1e-12))


def nonneg_ok(case, w, p, f):
    return bool(np.all(code(w, p, f, case) >= -1e-12))


def gibbs_ok(case, w, p, f):
    m = response(w, p, f, case)
    return abs(m[0, 1] - m[1, 0]) <= 1e-6 * np.abs(m).max() + 1e-10


def stable_ok(case, w, p, f):
    m = response(w, p, f, case)
    return np.linalg.eigvalsh((m + m.T) / 2).min() >= -1e-6 * np.abs(m).max() - 1e-10


CHECKS = {"absent_component_limit": absent_ok, "component_order_invariance": order_ok,
          "identical_gases_limit": identical_ok, "nonnegative_loadings": nonneg_ok,
          "gibbs_symmetry": gibbs_ok, "thermodynamic_stability": stable_ok}
CLAIMS = [(card, prop["id"]) for card, s in sorted(STATEMENTS.items()) for prop in s.get("properties", [])]


def test_every_statement_has_a_numerical_check():
    assert set(STATEMENTS) == set(CASES)


def with_ties(case, rng):
    """General states, then states with equal capacities (tie rule), then states with b f below 1e-4."""
    for k in range(STATES + 40):
        p, f = case["general"](rng), fug(rng)
        if k >= STATES and p.ndim == 2:
            p[1, 0] = p[0, 0]
            if k >= STATES + 20:
                f = logu(rng, 1e-9, 1e-6, 2)
        yield p, f


@pytest.mark.parametrize("card", sorted(CASES))
def test_statement_equations_match_the_code(card):
    case = CASES[card]
    rng = np.random.default_rng(20261202)
    for workflow in case["workflows"]:
        for p, f in with_ties(case, rng):
            q = code(workflow, p, f, case)
            if "mixture" in case:
                np.testing.assert_allclose(q, case["mixture"](workflow, p, f), rtol=1e-8, atol=1e-14)
            else:
                assert np.max(np.abs(case["residual"](p, f, q))) < 1e-9


@pytest.mark.parametrize("card,prop", CLAIMS)
def test_property_claims(card, prop):
    claim = next(p for p in STATEMENTS[card]["properties"] if p["id"] == prop)
    case = CASES[card]
    check = CHECKS[prop]
    status = claim["status"]
    example = claim.get("counterexample")
    if example:
        p, f = np.asarray(example["parameters"], float), np.asarray(example["fugacities_bar"], float)
        assert example["workflow"] in {w["id"] for w in json.loads(
            (ROOT / "formal" / "models" / f"{card}.json").read_text(encoding="utf-8"))["workflows"]}
        assert not check(case, example["workflow"], p, f)
        expected = example.get("expected", {})
        if "q" in expected:
            np.testing.assert_allclose(code(example["workflow"], p, f, case), expected["q"], rtol=1e-3, atol=1e-5)
        if "J" in expected:
            np.testing.assert_allclose(response(example["workflow"], p, f, case), expected["J"], rtol=1e-3, atol=1e-5)
    if status in ("unchecked", "fails"):
        assert status == "unchecked" or example
        return
    if status == "holds_if":
        # The condition of the claim: conditioned parameters, and the pairing of the sites where it matters.
        make = case["conditioned"][prop]
        workflows = case.get("conditioned_workflows", case["workflows"])
    else:
        make = case["identical"] if prop == "identical_gases_limit" else case["general"]
        workflows = case["workflows"]
    rng = np.random.default_rng(7)
    for workflow in workflows:
        for _ in range(STATES):
            p, f = make(rng), fug(rng)
            assert check(case, workflow, p, f), (workflow, p.tolist(), f.tolist())


def test_lv2_stability_counterexample_has_positive_loadings():
    claim = next(p for p in STATEMENTS["levan-vermeulen-approximation"]["properties"]
                 if p["id"] == "thermodynamic_stability")
    example = claim["counterexample"]
    q = code(example["workflow"], example["parameters"], example["fugacities_bar"])
    assert np.all(q > 0)
    assert np.linalg.det(response(example["workflow"], example["parameters"], example["fugacities_bar"])) < 0
