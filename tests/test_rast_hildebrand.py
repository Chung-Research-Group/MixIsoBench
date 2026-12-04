import math

import numpy as np
import pytest

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.rast_hildebrand import HildebrandRAST, fit_model, train

PRESSURES = np.geomspace(1e-3, 20., 25)
DSL = [PureIsotherm("DSL", (2.0, 3.0, 1.5, 0.2)), PureIsotherm("DSL", (1.2, 0.8, 2.4, 0.05))]


def toth(a, b, c):
    """Eq 12 of the paper, q = A P / (B + P**C)**(1/C), in the parameters (q, b, t) of the package."""
    return PureIsotherm("T", [a, b ** (-1. / c), c])


# Fictitious example of the paper: Toth constants in the text above Table 9, A_AB and C_AB above Table 10.
# The constants are for a pressure unit in which the total pressure of 101 kPa is 1.
FICTITIOUS = [toth(0.003, 0.05, 0.8), toth(0.002, 0.1, 1.2)]
# Table 10, "Fictitious Exp. Values": y1, x1, total loading.
TABLE_10 = [(0.05, 0.4441, 2.466e-3), (0.10, 0.5486, 2.582e-3), (0.20, 0.6509, 2.679e-3), (0.30, 0.7102, 2.727e-3),
            (0.40, 0.7533, 2.758e-3), (0.50, 0.7889, 2.781e-3), (0.60, 0.8209, 2.799e-3), (0.70, 0.8520, 2.813e-3),
            (0.80, 0.8853, 2.825e-3), (0.90, 0.9262, 2.832e-3), (0.95, 0.9543, 2.831e-3)]


def test_table_10_of_the_paper():
    model = HildebrandRAST(FICTITIOUS, -0.01, 100.)
    strict = HildebrandRAST(FICTITIOUS, -0.01, 100., "full")
    for y1, x1, total in TABLE_10:
        state = model.state([y1, 1. - y1])
        assert state["x"][0] == pytest.approx(x1, abs=2.5e-4)
        # Half a unit of the last printed digit, with the derivative of eq 5 on the factor alone.
        assert state["n"].sum() == pytest.approx(total, abs=6e-7)
    # The strict derivative at constant composition does not give the printed loadings.
    assert strict.state([0.05, 0.95])["n"].sum() == pytest.approx(2.3446e-3, rel=1e-4)
    assert strict.state([0.05, 0.95])["x"][0] == pytest.approx(model.state([0.05, 0.95])["x"][0], rel=1e-12)


def general_log_gamma(x, pure_loading, psi, strength, decay):
    """Eqs 6 to 8 as printed, with the double sum over the gases and A_jj = 0."""
    fraction = x / pure_loading / np.sum(x / pure_loading)                         # eq 7
    a = np.array([[0., strength], [strength, 0.]])
    out = np.zeros(2)
    for i in range(2):
        scaled = (1. - math.exp(-decay * psi)) / pure_loading[i] * a               # eq 8
        out[i] = sum((scaled[j, i] - .5 * scaled[j, k]) * fraction[j] * fraction[k]
                     for j in range(2) for k in range(2))                          # eq 6
    return out


@pytest.mark.parametrize("strength,decay", [(-1.5, 0.8), (0.9, 0.3), (-4., 5.)])
def test_state_satisfies_the_printed_equations(strength, decay):
    model = HildebrandRAST(DSL, strength, decay)
    f = np.array([0.7, 2.5])
    state = model.state(f)
    values = np.array([gas.evaluate_log(math.log(p)) for gas, p in zip(DSL, state["P0"])])
    pure_loading, _, potential = values.T
    assert potential[0] == pytest.approx(potential[1], rel=1e-9)                   # eq 2
    assert state["psi"] == pytest.approx(potential[0], rel=1e-9)
    log_gamma = general_log_gamma(state["x"], pure_loading, state["psi"], strength, decay)
    np.testing.assert_allclose(state["log_gamma"], log_gamma, rtol=1e-10)
    np.testing.assert_allclose(state["P0"] * np.exp(log_gamma) * state["x"], f, rtol=1e-8)      # eq 1
    assert state["x"].sum() == pytest.approx(1., abs=1e-14)                        # eq 3
    # Eq 5 with the derivative of the factor 1 - exp(-C psi) at constant pure-component loadings and fractions.
    step = 1e-6 * state["psi"]
    slope = (general_log_gamma(state["x"], pure_loading, state["psi"] + step, strength, decay)
             - general_log_gamma(state["x"], pure_loading, state["psi"] - step, strength, decay)) / (2 * step)
    total = 1. / (np.sum(state["x"] / pure_loading) + state["x"] @ slope)
    np.testing.assert_allclose(state["n"], total * state["x"], rtol=1e-8)          # eq 4


def test_ideal_solution_for_zero_strength():
    f = [0.7, 2.5]
    ideal = IASTModel(DSL).state(f)["n"]
    np.testing.assert_allclose(HildebrandRAST(DSL, 0., 1.).state(f)["n"], ideal, rtol=1e-12)


def test_low_coverage_limit_is_a_regular_solution_and_not_the_henry_law():
    # For psi -> 0, (1 - exp(-C psi)) / q_i0 -> C, so ln gamma_1 -> C A x_2**2 (eq 8 as printed).
    strength, decay = -1.5, 0.8
    low = np.array([7e-7, 2.5e-6])
    state = HildebrandRAST(DSL, strength, decay).state(low)
    np.testing.assert_allclose(state["log_gamma"], decay * strength * state["x"][::-1] ** 2, rtol=1e-4)
    henry = np.array([2.0 * 3.0 + 1.5 * 0.2, 1.2 * 0.8 + 2.4 * 0.05])
    # Eq 1 with f_i0 = psi / H_i, and eq 5 with the derivative of the factor: 1 / q_t = (1 + C A x_1 x_2) / psi.
    np.testing.assert_allclose(state["x"] * np.exp(state["log_gamma"]) * state["psi"] / henry, low, rtol=1e-4)
    total = state["psi"] / (1. + decay * strength * state["x"][0] * state["x"][1])
    assert state["n"].sum() == pytest.approx(total, rel=1e-4)
    assert not np.allclose(state["n"], henry * low, rtol=0.05)


def test_pure_limit_of_the_mixture():
    model = HildebrandRAST(DSL, -1.5, 0.8)
    for i, gas in enumerate(DSL):
        f = np.zeros(2)
        f[i] = 1.3
        state = model.state(f)
        assert state["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-12)
        assert state["n"][1 - i] == 0.
        f[1 - i] = 1e-9
        assert model.state(f)["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-6)
    assert model.state([0., 0.])["n"].tolist() == [0., 0.]


def test_component_order_and_equal_gases():
    f = np.array([0.7, 2.5])
    direct = HildebrandRAST(DSL, -1.5, 0.8).state(f)["n"]
    swapped = HildebrandRAST(DSL[::-1], -1.5, 0.8).state(f[::-1])["n"]
    np.testing.assert_allclose(swapped[::-1], direct, rtol=1e-9)
    # Two equal gases at equal fugacity have equal loadings. The model is not ideal for them if A is not zero.
    same = HildebrandRAST([DSL[0], DSL[0]], -1.5, 0.8).state([0.6, 0.6])
    assert same["n"][0] == pytest.approx(same["n"][1], rel=1e-10)
    assert same["n"].sum() > DSL[0].loading(1.2)


def cross_derivatives(model, f, step=1e-5):
    f = np.array(f)
    up, down = math.exp(step), math.exp(-step)
    dq1 = (model([f[0], f[1] * up])[0] - model([f[0], f[1] * down])[0]) / (2 * step)
    dq2 = (model([f[0] * up, f[1]])[1] - model([f[0] * down, f[1]])[1]) / (2 * step)
    return dq1, dq2


def test_reciprocity_holds_for_the_strict_derivative_only():
    f = [0.7, 2.5]
    dq1, dq2 = cross_derivatives(HildebrandRAST(DSL, -1.5, 0.8, "full"), f)
    assert dq1 == pytest.approx(dq2, rel=1e-6)
    # The reading of eq 5 that reproduces Table 10 is not exactly reciprocal. This records the size.
    dq1, dq2 = cross_derivatives(HildebrandRAST(DSL, -1.5, 0.8), f)
    assert abs(dq1 - dq2) > 1e-3 * abs(dq1)
    assert dq1 == pytest.approx(dq2, rel=0.5)


def test_fit_recovers_the_constants_of_table_10():
    model = HildebrandRAST(FICTITIOUS, -0.01, 100.)
    f = np.array([[y1, 1. - y1] for y1, _, _ in TABLE_10])
    q = np.array([model(state) for state in f])
    fitted = fit_model(FICTITIOUS, (f, q))
    assert fitted.strength == pytest.approx(-0.01, rel=1e-5)
    assert fitted.decay == pytest.approx(100., rel=1e-4)
    # The printed table itself (four digits) gives constants close to the ones used by the authors.
    printed = np.array([[x1 * total, (1. - x1) * total] for _, x1, total in TABLE_10])
    from_table = fit_model(FICTITIOUS, (f, printed))
    assert from_table.strength == pytest.approx(-0.01, rel=0.05)
    assert from_table.decay == pytest.approx(100., rel=0.1)


def test_trained_workflow_reproduces_generated_data():
    truth = HildebrandRAST(DSL, -1.5, 0.8)
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in DSL]
    f = np.array([[0.2, 1.8], [0.6, 1.4], [1.0, 1.0], [1.5, 0.5], [3.0, 5.0], [0.5, 9.0]])
    q = np.array([truth(state) for state in f])
    predict = train("RAST_Hildebrand", pure, calibration=(f, q))
    assert predict.model.strength == pytest.approx(-1.5, rel=2e-3)
    assert predict.model.decay == pytest.approx(0.8, rel=2e-3)
    state = np.array([0.9, 2.2])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), truth(state), rtol=1e-4)
    assert not outside
    assert predict([19., 19.])[2]
    assert predict([0.5, 0.])[:2] == pytest.approx((DSL[0].loading(0.5), 0.), rel=1e-5)
    reverse = train("RAST_Hildebrand", pure[::-1], calibration=(f[:, ::-1], q[:, ::-1]))
    np.testing.assert_allclose(reverse(state[::-1])[:2][::-1], (q1, q2), rtol=1e-5)


def test_rejects_bad_input():
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in DSL]
    with pytest.raises(ValueError, match="Unknown"):
        train("RAST_X", pure)
    with pytest.raises(ValueError, match="Two pure"):
        train("RAST_Hildebrand", pure[:1])
    with pytest.raises(ValueError, match="binary calibration"):
        train("RAST_Hildebrand", pure)
    with pytest.raises(ValueError, match="Four distinct"):
        train("RAST_Hildebrand", [(PRESSURES[:3], pure[0][1][:3]), pure[1]], calibration=([[1., 1.]], [[1., 1.]]))
    with pytest.raises(ValueError, match="two or more distinct"):
        fit_model(DSL, ([[1., 1.]], [[1., 1.]]))
    with pytest.raises(ValueError, match="positive calibration loading"):
        fit_model(DSL, ([[1., 1.], [2., 1.]], [[1., 0.], [2., 0.]]))
    with pytest.raises(ValueError, match="positive, finite C_12"):
        HildebrandRAST(DSL, -1., 0.)
    with pytest.raises(ValueError, match="excess_loading"):
        HildebrandRAST(DSL, -1., 1., "other")
    with pytest.raises(ValueError):
        HildebrandRAST(DSL, -1., 1.).state([1., -1.])
