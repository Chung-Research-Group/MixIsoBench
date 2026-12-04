import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.iast_modified_gamba import (FIT_FRACTION, ModifiedIAST,
                                                                     fit_langmuir_upper_range, fit_model, train)

PRESSURES = np.geomspace(1e-3, 20., 25)
LANGMUIR = [PureIsotherm("L", (3.0, 2.0)), PureIsotherm("L", (1.6, 0.4))]


def toth(a, b, c):
    """Eq 12 of the paper, q = A P / (B + P**C)**(1/C), in the parameters (q, b, t) of the package."""
    return PureIsotherm("T", [a, b ** (-1. / c), c])


# Fictitious ideal binary of the paper (text above Table 9). The constants are for a pressure unit in which the
# total pressure of 101 kPa is 1. "Experimental" values are classic IAST with the Toth isotherms.
TOTH = [toth(0.003, 0.05, 0.8), toth(0.002, 0.1, 1.2)]
# Langmuir fits of the paper to the range from half of the saturation load: (saturation load, K).
PAPER_LANGMUIR = [PureIsotherm("L", (0.00290, 28.30)), PureIsotherm("L", (0.00207, 8.20))]
PAPER_CONSTANT = -0.00567
# Table 9: y1, then x1 and total loading of the fictitious data, then x1 and total loading of the modified IAST.
TABLE_9 = [(0.05, 0.3359, 2.021e-3, 0.3339, 2.038e-3), (0.10, 0.5304, 2.158e-3, 0.5283, 2.184e-3),
           (0.20, 0.7375, 2.357e-3, 0.7356, 2.387e-3), (0.30, 0.8400, 2.490e-3, 0.8381, 2.516e-3),
           (0.40, 0.8980, 2.584e-3, 0.8962, 2.603e-3), (0.50, 0.9338, 2.653e-3, 0.9323, 2.663e-3),
           (0.60, 0.9573, 2.704e-3, 0.9561, 2.708e-3), (0.70, 0.9735, 2.744e-3, 0.9726, 2.741e-3),
           (0.80, 0.9851, 2.776e-3, 0.9845, 2.767e-3), (0.90, 0.9936, 2.801e-3, 0.9933, 2.787e-3),
           (0.95, 0.9970, 2.812e-3, 0.9969, 2.796e-3)]


def test_table_9_of_the_paper():
    classic = IASTModel(TOTH)
    modified = ModifiedIAST.from_delta_psi_star(PAPER_LANGMUIR, PAPER_CONSTANT, 1.)
    assert modified.delta_psi_star(1.) == pytest.approx(PAPER_CONSTANT, rel=1e-12)
    for y1, x_data, total_data, x_model, total_model in TABLE_9:
        f = [y1, 1. - y1]
        data = classic.state(f)
        assert data["x"][0] == pytest.approx(x_data, abs=1.5e-4)
        assert data["n"].sum() == pytest.approx(total_data, abs=6e-7)
        # The printed constants of the Langmuir fits and of Delta psi* have three or four digits.
        state = modified.state(f)
        assert state["x"][0] == pytest.approx(x_model, abs=1.5e-3)
        assert state["n"].sum() == pytest.approx(total_model, rel=2.5e-3)


def test_regression_of_the_paper_for_the_constant():
    f = np.array([[row[0], 1. - row[0]] for row in TABLE_9])
    q = np.array([IASTModel(TOTH).state(state)["n"] for state in f])

    def squares(constant):
        model = ModifiedIAST.from_delta_psi_star(PAPER_LANGMUIR, constant, 1.)
        return sum(((model(state) - target) ** 2).sum() for state, target in zip(f, q))

    # The paper minimises the sum of squares of the loading residuals and reports -0.00567.
    best = minimize_scalar(squares, bounds=(-0.008, -0.004), method="bounded", options={"xatol": 1e-10})
    assert best.x == pytest.approx(PAPER_CONSTANT, abs=1.5e-5)
    # The fit of the package scales each loading by its root-mean-square value.
    fitted = fit_model(PAPER_LANGMUIR, (f, q))
    assert fitted.delta_psi_star(1.) == pytest.approx(PAPER_CONSTANT, rel=0.02)
    # Eq 15 of the paper over the fictitious data gives the difference of the pure-component spreading pressures at P.
    classic = IASTModel(TOTH)

    def integrand(y1):
        n = classic.state([y1, 1. - y1])["n"]
        return n[1] / (1. - y1) - n[0] / y1

    exact = TOTH[1].spreading_pressure(1.) - TOTH[0].spreading_pressure(1.)
    assert quad(integrand, 1e-9, 1. - 1e-9, limit=400)[0] == pytest.approx(exact, rel=1e-6)
    assert exact == pytest.approx(-0.00566, abs=1e-5)


def printed_equations(pure, constant, pressure, y1):
    """Eqs 1, 3, 4, 5 and 9 of the paper, with numerical integrals of the pure-component isotherms from P to f_i0."""
    f = pressure * np.array([y1, 1. - y1])

    def integral(gas, upper):                                                  # right side of eq 9
        return quad(lambda v: gas.loading(math.exp(v)), math.log(pressure), math.log(upper),
                    epsabs=0., epsrel=1e-13)[0]

    def mismatch(logit):
        x1 = 1. / (1. + math.exp(-logit))
        x = np.array([x1, 1. - x1])
        reference = f / x                                                      # eq 1 and eq 3
        return integral(pure[0], reference[0]) - (integral(pure[1], reference[1]) + constant)

    logit = brentq(mismatch, -30., 30., xtol=1e-14, rtol=1e-14)
    x1 = 1. / (1. + math.exp(-logit))
    x = np.array([x1, 1. - x1])
    total = 1. / sum(xi / gas.loading(fi / xi) for xi, gas, fi in zip(x, pure, f))  # eq 5
    return total * x                                                           # eq 4


@pytest.mark.parametrize("constant,pressure,y1", [(-1.9, 2., 0.3), (-2.6, 2., 0.7), (-1.2, 0.5, 0.5)])
def test_code_agrees_with_the_printed_equations(constant, pressure, y1):
    model = ModifiedIAST.from_delta_psi_star(LANGMUIR, constant, pressure)
    np.testing.assert_allclose(model([pressure * y1, pressure * (1. - y1)]),
                               printed_equations(LANGMUIR, constant, pressure, y1), rtol=1e-8)


def test_classic_iast_is_the_case_of_zero_offset():
    f = [0.6, 1.9]
    classic = IASTModel(LANGMUIR).state(f)["n"]
    np.testing.assert_allclose(ModifiedIAST(LANGMUIR, 0.).state(f)["n"], classic, rtol=1e-12)
    # Delta psi* taken from the fitted pure-component isotherms themselves gives the classic IAST at any pressure.
    constant = LANGMUIR[1].spreading_pressure(2.5) - LANGMUIR[0].spreading_pressure(2.5)
    model = ModifiedIAST.from_delta_psi_star(LANGMUIR, constant, 2.5)
    assert model.offset == pytest.approx(0., abs=1e-14)
    np.testing.assert_allclose(model.state(f)["n"], classic, rtol=1e-12)


def test_constant_of_the_paper_changes_with_the_total_pressure():
    model = ModifiedIAST(LANGMUIR, 0.4)
    # d(Delta psi_2*)/d ln P = q_2(P) - q_1(P), from the definition of psi_i*.
    step = 1e-5
    slope = (model.delta_psi_star(2. * math.exp(step)) - model.delta_psi_star(2. * math.exp(-step))) / (2 * step)
    assert slope == pytest.approx(LANGMUIR[1].loading(2.) - LANGMUIR[0].loading(2.), rel=1e-8)
    # Eq 15: the integral over the model at constant total pressure returns the constant at that pressure.
    for pressure in (0.8, 2., 6.):
        def integrand(y1):
            n = model([pressure * y1, pressure * (1. - y1)])
            return n[1] / (1. - y1) - n[0] / y1
        value = quad(integrand, 1e-9, 1. - 1e-9, limit=400)[0]
        assert value == pytest.approx(model.delta_psi_star(pressure), rel=1e-6)


def test_pure_limit_and_component_order():
    model = ModifiedIAST(LANGMUIR, 0.4)
    for i, gas in enumerate(LANGMUIR):
        f = np.zeros(2)
        f[i] = 1.3
        state = model.state(f)
        assert state["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-12)
        assert state["n"][1 - i] == 0.
        f[1 - i] = 1e-10
        assert model.state(f)["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-6)
    f = np.array([0.6, 1.9])
    swapped = ModifiedIAST(LANGMUIR[::-1], -0.4).state(f[::-1])["n"]
    np.testing.assert_allclose(swapped[::-1], model.state(f)["n"], rtol=1e-10)
    same = ModifiedIAST([LANGMUIR[0], LANGMUIR[0]], 0.).state([0.3, 0.9])["n"]
    np.testing.assert_allclose(same, np.array([0.25, 0.75]) * LANGMUIR[0].loading(1.2), rtol=1e-12)


def test_reciprocity_of_the_loadings():
    model = ModifiedIAST(LANGMUIR, 0.4)
    f, step = np.array([0.6, 1.9]), 1e-5
    up, down = math.exp(step), math.exp(-step)
    dq1 = (model(f * [1., up])[0] - model(f * [1., down])[0]) / (2 * step)
    dq2 = (model(f * [up, 1.])[1] - model(f * [down, 1.])[1]) / (2 * step)
    assert dq1 == pytest.approx(dq2, rel=1e-6)


def test_no_henry_limit_for_a_nonzero_offset():
    model = ModifiedIAST(LANGMUIR, 0.4)
    low = np.array([1e-6, 1e-6])
    henry = np.array([3.0 * 2.0, 1.6 * 0.4]) * low
    loading = model(low)
    assert loading[0] == pytest.approx(henry[0], rel=1e-3)
    assert loading[1] < 1e-3 * henry[1]


def test_upper_range_rule_of_the_pure_fit():
    gas = TOTH[0]
    pressures = np.geomspace(1e-4, 30., 40)
    loading = np.array([gas.loading(p) for p in pressures])
    fit = fit_langmuir_upper_range(pressures, loading)
    used = pressures[loading >= FIT_FRACTION * loading.max()]
    assert fit.f_min == pytest.approx(used.min()) and fit.f_max == pytest.approx(30.)
    assert fit.f_min > pressures[0]
    # With fewer than four distinct fugacities in the upper range the fit uses all points.
    steep = np.array([0.1, 0.2, 0.3, 0.4, 5.0])
    fit = fit_langmuir_upper_range(np.array([1., 2., 3., 4., 5.]), steep)
    assert fit.f_min == pytest.approx(1.)


def test_trained_workflow_recovers_the_offset():
    truth = ModifiedIAST(LANGMUIR, 0.4)
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in LANGMUIR]
    f = np.array([[2. * y, 2. * (1. - y)] for y in (0.1, 0.3, 0.5, 0.7, 0.9)])
    q = np.array([truth(state) for state in f])
    predict = train("IAST_modified_Gamba", pure, calibration=(f, q))
    assert predict.model.offset == pytest.approx(0.4, rel=1e-5)
    assert predict.model.delta_psi_star(2.) == pytest.approx(truth.delta_psi_star(2.), rel=1e-5)
    state = np.array([0.8, 1.2])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), truth(state), rtol=1e-5)
    assert not outside
    # Another total fugacity than the one of the calibration states is flagged.
    assert predict([1.6, 2.4])[2] and predict([0.4, 0.6])[2]
    reverse = train("IAST_modified_Gamba", pure[::-1], calibration=(f[:, ::-1], q[:, ::-1]))
    assert reverse.model.offset == pytest.approx(-0.4, rel=1e-5)
    np.testing.assert_allclose(reverse(state[::-1])[:2][::-1], (q1, q2), rtol=1e-6)


def test_rejects_bad_input():
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in LANGMUIR]
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", pure)
    with pytest.raises(ValueError, match="Two pure"):
        train("IAST_modified_Gamba", pure[:1])
    with pytest.raises(ValueError, match="binary calibration"):
        train("IAST_modified_Gamba", pure)
    with pytest.raises(ValueError, match="Four distinct"):
        fit_langmuir_upper_range([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="positive fugacities"):
        fit_model(LANGMUIR, ([[1., 0.]], [[1., 1.]]))
    with pytest.raises(ValueError, match="positive calibration loading"):
        fit_model(LANGMUIR, ([[1., 1.], [2., 1.]], [[1., 0.], [2., 0.]]))
    with pytest.raises(ValueError, match="finite"):
        ModifiedIAST(LANGMUIR, math.nan)
    with pytest.raises(ValueError, match="positive total pressure"):
        ModifiedIAST.from_delta_psi_star(LANGMUIR, 0.1, 0.)
    with pytest.raises(ValueError):
        ModifiedIAST(LANGMUIR, 0.1).state([1., -1.])
