import math

import numpy as np
import pytest

from mixture_isotherms.core._solution import PureIsotherm
from mixture_isotherms.lattice.lee_lattice import LeeLattice, fit_model, interchange_from_point, train

PRESSURES = np.geomspace(1e-3, 20., 25)
# Gas 1 is the more volatile gas, as in the figures of the paper.
DSL = [PureIsotherm("DSL", (2.0, 3.0, 1.5, 0.2)), PureIsotherm("DSL", (1.2, 8.0, 2.4, 0.9))]
STATES = 2. * np.array([[y, 1. - y] for y in (0.1, 0.3, 0.5, 0.7, 0.9)])


def printed_equations(pure, f, x, pore_volume, rt):
    """Eqs 13, 14b, 16 to 18 and 20 to 26 of Lee (1973), term by term, at an adsorbed composition x.

    Return the two sides of eq 22b for A_12 = 0, the square root of eq 16, and the loadings of eqs 23 and 24.
    """
    total = f.sum()                                                                # P, with p_i = y_i P (eq 12b)
    volume_partial = np.array([pore_volume / gas.loading(p) for gas, p in zip(pure, f)])         # eq 13
    free_energy = rt * np.log(volume_partial * f / rt)                             # eq 14b
    phi = x * volume_partial / (x @ volume_partial)                                # eqs 17 and 18
    ideal_mixing = rt * (x @ np.log(phi))                                          # eq 16 without A_12
    root = math.sqrt(x[0] * x[1] * phi[0] * phi[1])
    volume_total = np.array([pore_volume / gas.loading(total) for gas in pure])    # eq 21
    mixture_volume = x @ volume_total                                              # eq 20
    left = rt * math.log(mixture_volume * total / rt)                              # eq 19 with V_gm = R T / P
    right = x @ free_energy + ideal_mixing                                         # eq 15 without A_12
    loading = x * pore_volume / mixture_volume                                     # eqs 23 and 24
    return left, right, root, loading


@pytest.mark.parametrize("branch", ["lower", "upper"])
@pytest.mark.parametrize("pore_volume,rt", [(0.23, 2.3), (1., 1.)])
def test_state_satisfies_the_printed_equations(branch, pore_volume, rt):
    interchange = 8.
    model = LeeLattice(DSL, interchange, branch)
    f = np.array([0.6, 1.4])
    state = model.state(f)
    left, right, root, loading = printed_equations(DSL, f, state["x"], pore_volume, rt)
    a12 = interchange * rt
    assert left == pytest.approx(right + root * a12, abs=1e-10 * rt)               # eqs 15, 16, 19, 22b
    np.testing.assert_allclose(state["n"], loading, rtol=1e-12)
    # Eq 25: the pure-component loadings are taken at the total pressure.
    at_total = np.array([gas.loading(2.) for gas in DSL])
    assert (state["n"] / at_total).sum() == pytest.approx(1., abs=1e-12)
    # Eq 26 returns A_12 from the composition of the point.
    assert (left - right) / root == pytest.approx(a12, rel=1e-10)
    assert interchange_from_point(DSL, f, state["n"]) == pytest.approx(interchange, rel=1e-10)


def test_two_roots_and_no_root():
    f = np.array([0.6, 1.4])
    lower, upper = (LeeLattice(DSL, 8., branch).state(f)["x"][0] for branch in ("lower", "upper"))
    assert lower < 0.3 < upper
    # L is positive at both ends, so a small A_12 gives no root.
    terms = LeeLattice(DSL, 8.)._terms(f)
    assert LeeLattice._closure(np.array([-30., 30.]), 8., terms).min() > 0.
    with pytest.raises(ValueError, match="no root"):
        LeeLattice(DSL, 2.).state(f)
    # Close to a pure gas the equation has no root for this A_12.
    with pytest.raises(ValueError, match="no root"):
        LeeLattice(DSL, 8.).state([1.999, 0.001])
    # Two equal gases: the equation is symmetric and its two roots are x and 1 - x, not x = y.
    same = [DSL[0], DSL[0]]
    x_low = LeeLattice(same, 8., "lower").state([1., 1.])["x"][0]
    x_high = LeeLattice(same, 8., "upper").state([1., 1.])["x"][0]
    assert x_low + x_high == pytest.approx(1., abs=1e-10)
    assert x_low < 0.2


def test_pure_gas_states():
    model = LeeLattice(DSL, 8.)
    for i, gas in enumerate(DSL):
        f = np.zeros(2)
        f[i] = 1.3
        state = model.state(f)
        assert state["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-14)
        assert state["n"][1 - i] == 0. and state["x"][i] == 1.
    assert model.state([0., 0.])["n"].tolist() == [0., 0.]


def test_component_order_changes_the_branch():
    f = np.array([0.6, 1.4])
    for branch, other in (("lower", "upper"), ("upper", "lower")):
        direct = LeeLattice(DSL, 8., branch).state(f)["n"]
        swapped = LeeLattice(DSL[::-1], 8., other).state(f[::-1])["n"]
        np.testing.assert_allclose(swapped[::-1], direct, rtol=1e-10)


@pytest.mark.parametrize("branch", ["lower", "upper"])
def test_fit_recovers_the_interchange_parameter(branch):
    truth = LeeLattice(DSL, 8., branch)
    q = np.array([truth(state) for state in STATES])
    fitted = fit_model(DSL, (STATES, q))
    assert fitted.branch == branch
    assert fitted.interchange == pytest.approx(8., rel=1e-8)
    # The other order of the gases gives the other branch and the same loadings.
    reverse = fit_model(DSL[::-1], (STATES[:, ::-1], q[:, ::-1]))
    assert reverse.branch != branch
    assert reverse.interchange == pytest.approx(8., rel=1e-8)
    np.testing.assert_allclose(reverse(STATES[1][::-1])[::-1], q[1], rtol=1e-8)


def test_fit_with_scatter_stays_near_the_estimates_of_eq_26():
    truth = LeeLattice(DSL, 8.)
    rng = np.random.default_rng(3)
    q = np.array([truth(state) for state in STATES]) * (1. + 0.02 * rng.standard_normal((5, 2)))
    estimates = [interchange_from_point(DSL, state, target) for state, target in zip(STATES, q)]
    fitted = fit_model(DSL, (STATES, q))
    assert fitted.branch == "lower"
    assert min(estimates) <= fitted.interchange <= max(estimates)
    assert fitted.interchange == pytest.approx(8., rel=0.05)


def test_trained_workflow_reproduces_generated_data():
    truth = LeeLattice(DSL, 8.)
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in DSL]
    q = np.array([truth(state) for state in STATES])
    predict = train("Lee_lattice", pure, calibration=(STATES, q))
    assert predict.model.interchange == pytest.approx(8., rel=1e-3)
    assert predict.model.branch == "lower"
    state = np.array([0.9, 2.2])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), truth(state), rtol=1e-4)
    assert not outside
    # The pure-component isotherms are needed at the total fugacity, which is above the pure-component data here.
    assert predict([12., 12.])[2]
    assert predict([0.5, 0.])[:2] == pytest.approx((DSL[0].loading(0.5), 0.), rel=1e-5)
    assert not predict([0.5, 0.])[2]
    reverse = train("Lee_lattice", pure[::-1], calibration=(STATES[:, ::-1], q[:, ::-1]))
    np.testing.assert_allclose(reverse(state[::-1])[:2][::-1], (q1, q2), rtol=1e-5)


def test_rejects_bad_input():
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in DSL]
    with pytest.raises(ValueError, match="Unknown"):
        train("Lee_X", pure)
    with pytest.raises(ValueError, match="Two pure"):
        train("Lee_lattice", pure[:1])
    with pytest.raises(ValueError, match="binary calibration"):
        train("Lee_lattice", pure)
    with pytest.raises(ValueError, match="Four distinct"):
        train("Lee_lattice", [(PRESSURES[:3], pure[0][1][:3]), pure[1]], calibration=([[1., 1.]], [[1., 1.]]))
    with pytest.raises(ValueError, match="positive loadings of both gases"):
        fit_model(DSL, ([[1., 1.]], [[1., 0.]]))
    with pytest.raises(ValueError, match="positive and finite"):
        LeeLattice(DSL, 0.)
    with pytest.raises(ValueError, match="branch"):
        LeeLattice(DSL, 8., "middle")
    with pytest.raises(ValueError, match="nonnegative fugacities"):
        LeeLattice(DSL, 8.).state([1., -1.])
    with pytest.raises(ValueError, match="Eq 26"):
        interchange_from_point(DSL, [1., 1.], [1., 0.])
