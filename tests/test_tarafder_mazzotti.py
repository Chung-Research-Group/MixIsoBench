import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.tarafder_mazzotti import ExplicitBinary, Quadratic, explicit_binary, fit_pair, train

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# q_s, K1a, K1b of the quadratic isotherm and K2a, K2b of the BET isotherm.
QS, K1A, K1B, K2A, K2B = 2.0, 1.5, 0.9, 0.7, 0.05
STATES = ([0.6, 1.9], [5., 0.1], [0.02, 3.], [2., 15.])


def bet(c, ka=K2A, kb=K2B):
    return QS * ka * c / ((1. - kb * c) * (1. - kb * c + ka * c))                 # eqs 9 and 18


def quadratic_langmuir(windows=WINDOWS):
    return ExplicitBinary(QS, (K1A, K1B), (K2A, 0.), 0, windows)


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def test_code_is_the_printed_equations_22_and_23():
    for c1, c2 in STATES:
        free = 1. - K2B * c2
        lead = K1A * free - K1B * c1
        z1 = c1 * (lead + math.sqrt(lead ** 2 + 4. * K1B * (K1A * c1 + K2A * c2) * free)) / (
            2. * (K1A * c1 + K2A * c2))                                           # eq 22
        z2 = 1. - z1                                                              # eq 11
        total = QS / (z1 * (z1 ** 2 + K1A * c1 * z1 + K1B * c1 ** 2) / ((K1A * z1 + 2. * K1B * c1) * c1)
                      + (z2 - K2B * c2) * (z2 - K2B * c2 + K2A * c2) / (K2A * c2))   # eq 23
        q1, q2, reference1, reference2 = explicit_binary(QS, K1A, K1B, K2A, K2B, c1, c2)
        np.testing.assert_allclose((q1, q2), (total * z1, total * z2), rtol=1e-12)   # eq 12
        np.testing.assert_allclose((reference1, reference2), (c1 / z1, c2 / z2), rtol=1e-12)   # eq 2
        # Eq 21, the quadratic equation for z_1.
        assert (z1 ** 2 * (K1A * c1 + K2A * c2) - z1 * (K1A * c1 * free - K1B * c1 ** 2)
                - K1B * c1 ** 2 * free) == pytest.approx(0., abs=1e-12)


def test_special_cases_of_equations_24_to_27():
    c1, c2 = 0.6, 0.9
    # Quadratic and Langmuir, eqs 24 and 25 (K2b = 0).
    z1 = c1 * ((K1A - K1B * c1) + math.sqrt((K1A - K1B * c1) ** 2 + 4. * K1B * (K1A * c1 + K2A * c2))) / (
        2. * (K1A * c1 + K2A * c2))
    z2 = 1. - z1
    total = QS / (z1 * (z1 ** 2 + K1A * c1 * z1 + K1B * c1 ** 2) / ((K1A * z1 + 2. * K1B * c1) * c1)
                  + z2 * (z2 + K2A * c2) / (K2A * c2))
    np.testing.assert_allclose(explicit_binary(QS, K1A, K1B, K2A, 0., c1, c2)[:2], (total * z1, total * z2),
                               rtol=1e-12)
    # Quadratic and anti-Langmuir, eqs 26 and 27 (K2a = K2b = K2).
    k2 = 0.4
    lead = K1A * (1. - k2 * c2) - K1B * c1
    z1 = c1 * (lead + math.sqrt(lead ** 2 + 4. * K1B * (K1A * c1 + k2 * c2) * (1. - k2 * c2))) / (
        2. * (K1A * c1 + k2 * c2))
    z2 = 1. - z1
    total = QS / (z1 * (z1 ** 2 + K1A * c1 * z1 + K1B * c1 ** 2) / ((K1A * z1 + 2. * K1B * c1) * c1)
                  + z2 * (z2 - k2 * c2) / (k2 * c2))
    np.testing.assert_allclose(explicit_binary(QS, K1A, K1B, k2, k2, c1, c2)[:2], (total * z1, total * z2),
                               rtol=1e-12)
    # The anti-Langmuir isotherm of eq 7 is the BET isotherm with Ka = Kb.
    assert bet(0.9, k2, k2) == pytest.approx(QS * k2 * 0.9 / (1. - k2 * 0.9))


def test_integrals_of_the_pure_isotherms_are_equations_15_and_16():
    gas = Quadratic(QS, K1A, K1B)
    for c in (1e-4, 0.3, 4., 60.):
        loading, slope, potential = gas.evaluate_log(math.log(c))
        assert loading == pytest.approx(QS * (K1A + 2. * K1B * c) * c / (1. + K1A * c + K1B * c * c), rel=1e-13)  # eq 8
        assert potential == pytest.approx(QS * math.log(1. + K1A * c + K1B * c * c), rel=1e-12)        # eq 15
        assert potential == pytest.approx(quad(lambda v: gas.loading(math.exp(v)), -50., math.log(c),
                                               epsabs=1e-13, epsrel=1e-12, limit=400)[0], rel=1e-9)
        step = 1e-6
        assert slope == pytest.approx((gas.loading(c * math.exp(step)) - gas.loading(c * math.exp(-step)))
                                      / (2 * step), rel=1e-6)
    for c in (0.3, 4., 15.):
        integral = quad(lambda v: bet(math.exp(v)), -50., math.log(c), epsabs=1e-13, epsrel=1e-12, limit=400)[0]
        assert integral == pytest.approx(QS * math.log((1. - K2B * c + K2A * c) / (1. - K2B * c)), rel=1e-9)   # eq 16
    # K1b = 0 and K1b = K1a**2 / 4 are Langmuir isotherms of capacity q_s and 2 q_s.
    assert Quadratic(QS, K1A, 0.).loading(0.8) == pytest.approx(QS * K1A * 0.8 / (1. + K1A * 0.8))
    assert Quadratic(QS, K1A, K1A ** 2 / 4.).loading(0.8) == pytest.approx(2. * QS * K1A * 0.4 / (1. + K1A * 0.4))


def test_explicit_solution_equals_the_numerical_iast_solver():
    model = quadratic_langmuir()
    reference = IASTModel([Quadratic(QS, K1A, K1B), PureIsotherm("L", (QS, K2A))])
    for state in STATES + ([1e-9, 2.], [3., 1e-9], [1e-6, 1e-6]):
        solved = reference.state(state)
        np.testing.assert_allclose(model(state)[:2], solved["n"], rtol=1e-8)
        np.testing.assert_allclose(explicit_binary(QS, K1A, K1B, K2A, 0., *state)[2:], solved["P0"], rtol=1e-8)
    # Langmuir isotherms with a ratio of two of the saturation capacities.
    pair = ExplicitBinary(QS, (K1A, K1A ** 2 / 4.), (K2A, 0.), 0, WINDOWS)
    langmuir = IASTModel([PureIsotherm("L", (2. * QS, K1A / 2.)), PureIsotherm("L", (QS, K2A))])
    for state in STATES:
        np.testing.assert_allclose(pair(state)[:2], langmuir.state(state)["n"], rtol=1e-8)


def test_bet_pair_equals_an_independent_solution_of_equal_spreading_pressure():
    gas = Quadratic(QS, K1A, K1B)
    for c1, c2 in STATES:
        def gap(z1):
            reference1, reference2 = c1 / z1, c2 / (1. - z1)
            return (math.log(1. + K1A * reference1 + K1B * reference1 ** 2)
                    - math.log((1. - K2B * reference2 + K2A * reference2) / (1. - K2B * reference2)))   # eq 19

        z1 = brentq(gap, 1e-12, 1. - K2B * c2 - 1e-12, xtol=1e-15, rtol=1e-15)
        total = 1. / (z1 / gas.loading(c1 / z1) + (1. - z1) / bet(c2 / (1. - z1)))   # eq 5
        np.testing.assert_allclose(explicit_binary(QS, K1A, K1B, K2A, K2B, c1, c2)[:2],
                                   (total * z1, total * (1. - z1)), rtol=1e-9)
    with pytest.raises(ValueError, match="BET"):
        explicit_binary(QS, K1A, K1B, K2A, K2B, 1., 1. / K2B)


def test_gibbs_adsorption_reciprocity():
    d12, d21 = reciprocity(quadratic_langmuir(), [0.6, 1.9])
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0
    d12, d21 = reciprocity(ExplicitBinary(QS, (K1A, K1B), (K2A, K2B), 0, WINDOWS), [2., 15.])
    assert d12 == pytest.approx(d21, rel=1e-6)


def test_limits():
    model = quadratic_langmuir()
    pure = (Quadratic(QS, K1A, K1B).loading, lambda c: QS * K2A * c / (1. + K2A * c))
    assert model([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = model(f)
        assert out[i] == pytest.approx(pure[i](0.8), rel=1e-12)
        assert out[1 - i] == 0. and not out[2]
        f[1 - i] = 1e-13
        assert model(f)[i] == pytest.approx(out[i], rel=1e-9)
    # Henry limit.
    np.testing.assert_allclose(model([2e-8, 3e-8])[:2], QS * np.array([K1A, K2A]) * [2e-8, 3e-8], rtol=1e-6)
    # Two identical gases share the pure-component loading at the total fugacity (K1b = 0 is the Langmuir isotherm).
    twin = ExplicitBinary(QS, (K2A, 0.), (K2A, 0.), 0, WINDOWS)
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * pure[1](1.2), rtol=1e-12)
    # Component order.
    swapped = ExplicitBinary(QS, (K1A, K1B), (K2A, 0.), 1, WINDOWS)
    np.testing.assert_allclose(swapped([1.9, 0.6])[:2][::-1], model([0.6, 1.9])[:2], rtol=1e-12)
    # The flag reports a pure reference fugacity outside the fitted range.
    assert not model([0.6, 1.9])[2] and model([5., 0.1])[2] and model([30., 0.])[2]


def test_training_recovers_parameters_and_the_assignment():
    truth = Quadratic(QS, K1A, K1B)
    pure = [(PRESSURES, truth.loading(PRESSURES)), (PRESSURES, QS * K2A * PRESSURES / (1. + K2A * PRESSURES))]
    capacity, quadratic, affinity, gas, squares = fit_pair(pure)
    np.testing.assert_allclose((capacity, *quadratic, affinity), (QS, K1A, K1B, K2A), rtol=1e-6)
    assert gas == 0 and squares < 1e-20
    trained = train("IAST_explicit_TM", pure)
    np.testing.assert_allclose(trained([0.6, 1.9])[:2], quadratic_langmuir()([0.6, 1.9])[:2], rtol=1e-6)
    reverse = train("IAST_explicit_TM", pure[::-1])
    assert reverse.quadratic_gas == 1
    np.testing.assert_allclose(reverse([1.9, 0.6])[:2][::-1], trained([0.6, 1.9])[:2], rtol=1e-8)
    # Two Langmuir isotherms with capacities 4 and 2: the gas of capacity 4 takes the quadratic isotherm.
    langmuir = [(PRESSURES, 2. * 0.3 * PRESSURES / (1. + 0.3 * PRESSURES)),
                (PRESSURES, 4. * 1.2 * PRESSURES / (1. + 1.2 * PRESSURES))]
    capacity, quadratic, affinity, gas, squares = fit_pair(langmuir)
    np.testing.assert_allclose((capacity, *quadratic, affinity), (2., 2.4, 1.44, 0.3), rtol=1e-6)
    assert gas == 1


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        train("IAST_explicit_TM", [(np.array([1., 2., 3.]), np.array([.3, .5, .6]))] * 2)
    with pytest.raises(ValueError, match="do not identify"):
        train("IAST_explicit_TM", [(PRESSURES, 0.1 * PRESSURES), (PRESSURES, 0.3 * PRESSURES)])
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("IAST_explicit_TM", [(PRESSURES, 0.1 * PRESSURES)])
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_explicit", [])
    with pytest.raises(ValueError, match="nonnegative"):
        quadratic_langmuir()([0.2, -0.1])
    with pytest.raises(ValueError, match="Kb >= 0"):
        Quadratic(1., 1., -1.)
