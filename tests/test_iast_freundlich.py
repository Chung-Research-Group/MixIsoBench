import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.adsorbed_solution.iast_freundlich import Freundlich, fit_freundlich, iast_state, train

PRESSURES = np.geomspace(1e-3, 20., 25)
GASES = [Freundlich(2.4, 3.2), Freundlich(0.9, 1.7)]
# Table 8 of Gamba et al. (1989), classic IAST with the Freundlich isotherm: H2S and CO2 on H-mordenite.
# The pressure of that system is 16 kPa. The values are used here as printed, without a change of units.
TABLE_8 = [Freundlich(3.09e-3, 4.66), Freundlich(2.22e-3, 2.91)]


def printed_equations(pure, partial):
    """Eqs 1 to 5 of Gamba et al. (1989) with activity coefficients of one, written term by term.

    The spreading pressure of eq 2 is a numerical integral of the pure-component isotherm, and the unknown of eq 3 is
    the adsorbed mole fraction of gas 1. The module solves for the spreading pressure in closed form instead.
    """
    def potential(gas, pressure):                                             # eq 2
        top = math.log(pressure)
        return quad(lambda v: gas.loading(math.exp(v)), top - 70. * gas.beta, top,
                    epsabs=0., epsrel=1e-13, limit=400)[0]

    def mismatch(x1):                                                         # eq 1: P y_i = p_i0 x_i
        return potential(pure[0], partial[0] / x1) - potential(pure[1], partial[1] / (1. - x1))

    x1 = brentq(mismatch, 1e-12, 1. - 1e-12, xtol=1e-15, rtol=1e-15)
    x = np.array([x1, 1. - x1])                                               # eq 3
    reference = np.asarray(partial) / x
    total = 1. / sum(xi / gas.loading(p) for xi, gas, p in zip(x, pure, reference))   # eq 5
    return total * x, x                                                       # eq 4


@pytest.mark.parametrize("pure,partial", [(TABLE_8, (16. * 0.3, 16. * 0.7)), (TABLE_8, (16. * 0.02, 16. * 0.98)),
                                          (GASES, (0.6, 1.9)), (GASES, (1e-4, 12.))])
def test_code_agrees_with_the_printed_equations(pure, partial):
    loading, x = printed_equations(pure, partial)
    state = iast_state(pure, partial)
    np.testing.assert_allclose(state["n"], loading, rtol=1e-8)
    np.testing.assert_allclose(state["x"], x, rtol=1e-8)
    assert state["x"].sum() == pytest.approx(1., abs=1e-14)
    np.testing.assert_allclose(state["P0"], np.asarray(partial) / state["x"], rtol=1e-12)


def test_pure_isotherm_slope_and_spreading_pressure():
    gas = GASES[0]
    for fugacity in (1e-5, 0.3, 40.):
        loading, slope, potential = gas.evaluate_log(math.log(fugacity))
        step = 1e-6
        difference = (gas.loading(fugacity * math.exp(step)) - gas.loading(fugacity * math.exp(-step))) / (2 * step)
        integral = quad(lambda v: gas.loading(math.exp(v)), math.log(fugacity) - 70. * gas.beta, math.log(fugacity),
                        epsabs=0., epsrel=1e-13, limit=400)[0]
        assert loading == pytest.approx(2.4 * fugacity ** (1. / 3.2), rel=1e-13)
        assert slope == pytest.approx(difference, rel=1e-8)
        assert potential == pytest.approx(integral, rel=1e-10)
        assert gas.spreading_pressure(fugacity) == pytest.approx(potential, rel=1e-13)
    assert gas.evaluate_log(-math.inf) == (0., 0., 0.)


@pytest.mark.parametrize("partial", [(0.6, 1.9), (1e-6, 3.), (25., 1e-3), (1e-9, 1e-9), (300., 800.)])
def test_same_loadings_as_the_general_iast_solver(partial):
    reference = IASTModel(GASES).state(partial)
    state = iast_state(GASES, partial)
    np.testing.assert_allclose(state["n"], reference["n"], rtol=1e-9)
    np.testing.assert_allclose(state["P0"], reference["P0"], rtol=1e-9)
    assert state["psi"] == pytest.approx(reference["psi"], rel=1e-9)


def test_equal_beta_has_the_explicit_solution():
    pure = [Freundlich(2.4, 2.5), Freundlich(0.9, 2.5)]
    f = np.array([0.4, 3.1])
    strength = np.array([2.4, 0.9]) ** 2.5 * f
    np.testing.assert_allclose(iast_state(pure, f)["n"], strength * strength.sum() ** (1. / 2.5 - 1.), rtol=1e-12)


def test_pure_limit_of_the_mixture():
    for i, gas in enumerate(GASES):
        f = np.zeros(2)
        f[i] = 1.3
        state = iast_state(GASES, f)
        assert state["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-14)
        assert state["n"][1 - i] == 0. and state["x"][i] == 1. and math.isnan(state["P0"][1 - i])
        f[1 - i] = 1e-12
        trace = iast_state(GASES, f)
        assert trace["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-6)
        assert 0. < trace["n"][1 - i] < 1e-4
    assert iast_state(GASES, [0., 0.])["n"].tolist() == [0., 0.]


def test_linear_isotherms_do_not_compete():
    # beta = 1 is the Henry law. The Freundlich isotherm has no Henry limit for beta > 1.
    pure = [Freundlich(2.4, 1.), Freundlich(0.9, 1.)]
    np.testing.assert_allclose(iast_state(pure, [0.4, 3.1])["n"], [2.4 * 0.4, 0.9 * 3.1], rtol=1e-12)


def test_two_identical_gases_share_the_pure_loading():
    gas = GASES[0]
    state = iast_state([gas, gas], [0.3, 0.9])
    np.testing.assert_allclose(state["n"], np.array([0.25, 0.75]) * gas.loading(1.2), rtol=1e-12)
    np.testing.assert_allclose(state["P0"], [1.2, 1.2], rtol=1e-12)


def test_component_order():
    f = np.array([0.6, 1.9])
    direct = iast_state(GASES, f)["n"]
    swapped = iast_state(GASES[::-1], f[::-1])["n"]
    np.testing.assert_allclose(swapped[::-1], direct, rtol=1e-12)


@pytest.mark.parametrize("partial", [(0.6, 1.9), (0.01, 5.), (30., 0.2)])
def test_reciprocity_of_the_loadings(partial):
    # IAST obeys the Gibbs adsorption isotherm: q_i = d(psi)/d(ln f_i), so dq1/dln f2 = dq2/dln f1.
    f, step = np.array(partial), 1e-5
    up, down = np.exp(step), np.exp(-step)
    dq1 = (iast_state(GASES, f * [1., up])["n"][0] - iast_state(GASES, f * [1., down])["n"][0]) / (2 * step)
    dq2 = (iast_state(GASES, f * [up, 1.])["n"][1] - iast_state(GASES, f * [down, 1.])["n"][1]) / (2 * step)
    assert dq1 == pytest.approx(dq2, rel=1e-6)
    assert dq1 < 0.
    dpsi = (iast_state(GASES, f * [up, 1.])["psi"] - iast_state(GASES, f * [down, 1.])["psi"]) / (2 * step)
    assert dpsi == pytest.approx(iast_state(GASES, f)["n"][0], rel=1e-8)


def test_fit_recovers_parameters_and_trained_model_is_iast():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    for gas, (f, q) in zip(GASES, pure):
        fitted = fit_freundlich(f, q)
        np.testing.assert_allclose((fitted.coefficient, fitted.beta), (gas.coefficient, gas.beta), rtol=1e-7)
    # A point at zero fugacity with zero loading is permitted and is not used.
    fitted = fit_freundlich(np.r_[0., PRESSURES], np.r_[0., GASES[1].loading(PRESSURES)])
    assert fitted.beta == pytest.approx(1.7, rel=1e-7)
    predict = train("IAST_F", pure)
    state = np.array([0.6, 1.9])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), iast_state(GASES, state)["n"], rtol=1e-6)
    assert not outside
    # The reference fugacity of the weaker gas is above the largest fitted fugacity here.
    assert predict([15., 15.])[2]
    assert not predict([0.5, 0.])[2] and predict([0.5, 0.])[1] == 0.
    np.testing.assert_allclose(train("IAST_F", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-8)


def test_fit_keeps_the_exponent_in_the_stated_range():
    # A convex isotherm has an exponent above one. The fit stops at the linear isotherm (beta = 1).
    convex = fit_freundlich(PRESSURES, 0.2 * PRESSURES ** 1.5)
    assert convex.beta == pytest.approx(1., abs=1e-12)
    # A Langmuir isotherm is not a power law. The fit still returns a concave Freundlich isotherm.
    langmuir = fit_freundlich(PRESSURES, 3. * PRESSURES / (1. + PRESSURES))
    assert 1. < langmuir.beta < 100.


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_freundlich([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="Four distinct"):
        fit_freundlich(PRESSURES, np.zeros_like(PRESSURES))
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        fit_freundlich(np.r_[0., PRESSURES], np.r_[0.1, GASES[0].loading(PRESSURES)])
    with pytest.raises(ValueError, match="beta > 0"):
        Freundlich(1., 0.)
    with pytest.raises(ValueError, match="beta > 0"):
        Freundlich(-1., 2.)
    with pytest.raises(ValueError, match="nonnegative fugacities"):
        iast_state(GASES, [1., -1.])
    with pytest.raises(ValueError, match="nonnegative fugacities"):
        iast_state(GASES, [1., 2., 3.])
    with pytest.raises(ValueError, match="Two Freundlich"):
        iast_state(GASES[:1], [1., 2.])
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    with pytest.raises(ValueError, match="Two pure"):
        train("IAST_F", [(PRESSURES, GASES[0].loading(PRESSURES))])
