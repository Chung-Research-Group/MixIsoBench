import math

import numpy as np
import pytest

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.ilic_quadratic import (ExplicitQuadratic, adsorbed_fractions,
                                                                cubic_coefficients, explicit_binary, fit_pair,
                                                                paper_fraction, train)
from mixture_isotherms.adsorbed_solution.tarafder_mazzotti import Quadratic
from mixture_isotherms.adsorbed_solution import tarafder_mazzotti

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# Section 4.1 of the paper, first example: Q* = 5, (b_11, b_12) = (1, 2), (b_21, b_22) = (2, 3).
QS, FIRST, SECOND = 5.0, (1.0, 2.0), (2.0, 3.0)
STATES = ([1., 1.], [0.3, 2.], [4., 0.2], [5., 5.], [0.02, 0.05])
TRACES = ([1e-9, 2.], [3., 1e-9], [1e-7, 1e-7], [1e-12, 1.], [1., 1e-12])


def quadratic(c, capacity, pair):
    b1, b2 = pair
    return capacity * (b1 + 2. * b2 * c) * c / (1. + b1 * c + b2 * c * c)            # eq 4


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def test_code_is_the_printed_equations_10_to_16_and_a1_to_a7():
    for x, y in STATES:
        a, b, c, d = cubic_coefficients(x, y, FIRST, SECOND)
        alpha, beta, gamma = FIRST[0] / SECOND[0], FIRST[1] / SECOND[0], SECOND[1] / SECOND[0]   # eq 14
        assert (a, b, c, d) == pytest.approx((alpha * x + y, x * (beta * x - 2. * alpha) - y * (1. + gamma * y),
                                              x * (alpha - 2. * beta * x), beta * x * x))    # eq 13
        assert a + b + c + d == pytest.approx(-gamma * y * y, abs=1e-12)                     # F(1), eq A6
        assert 3. * a + 2. * b + c == pytest.approx(y * (1. - 2. * gamma * y), abs=1e-12)    # eq A7b
        z1 = paper_fraction(x, y, FIRST, SECOND)                                             # eq 15
        assert 0 < z1 < 1                                                                    # eq A1
        assert ((a * z1 + b) * z1 + c) * z1 + d == pytest.approx(0., abs=1e-12)              # eq 12
        # Eq 10: equal spreading pressure of eq 9 with c0_i = c_i / z_i (eq 11).
        c1, c2 = x / z1, y / (1. - z1)
        assert 1. + FIRST[0] * c1 + FIRST[1] * c1 ** 2 == pytest.approx(1. + SECOND[0] * c2 + SECOND[1] * c2 ** 2)
        total = 1. / (z1 / quadratic(c1, QS, FIRST) + (1. - z1) / quadratic(c2, QS, SECOND))   # eq 16a
        np.testing.assert_allclose(explicit_binary(QS, FIRST, SECOND, x, y),
                                   (total * z1, total * (1. - z1), c1, c2), rtol=1e-11)
        np.testing.assert_allclose(adsorbed_fractions(x, y, FIRST, SECOND), (z1, 1. - z1), rtol=1e-11)


def test_explicit_solution_equals_the_numerical_iast_solver():
    model = ExplicitQuadratic(QS, (FIRST, SECOND), WINDOWS)
    reference = IASTModel(model.pure())
    for state in STATES + TRACES:
        solved = reference.state(state)
        np.testing.assert_allclose(model(state)[:2], solved["n"], rtol=1e-10)
        np.testing.assert_allclose(explicit_binary(QS, FIRST, SECOND, *state)[2:], solved["P0"], rtol=1e-10)
    # An S-shaped isotherm (b_1**2 < 4 b_2) against a dual-site isotherm (b_1**2 > 4 b_2).
    pair = ((0.3, 2.0), (3.0, 0.5))
    model = ExplicitQuadratic(1.7, pair, WINDOWS)
    reference = IASTModel(model.pure())
    for state in STATES + TRACES:
        np.testing.assert_allclose(model(state)[:2], reference.state(state)["n"], rtol=1e-10)


def test_langmuir_special_cases():
    # b_12 = b_22 = 0: extended Langmuir with capacity Q*.
    for x, y in STATES:
        q = explicit_binary(QS, (1.5, 0.), (0.4, 0.), x, y)[:2]
        np.testing.assert_allclose(q, QS * np.array([1.5 * x, 0.4 * y]) / (1. + 1.5 * x + 0.4 * y), rtol=1e-12)
    # b_22 = 0: the quadratic and Langmuir pair of Tarafder and Mazzotti, their eqs 24 and 25.
    for x, y in STATES + TRACES:
        np.testing.assert_allclose(explicit_binary(QS, FIRST, (0.7, 0.), x, y)[:2],
                                   tarafder_mazzotti.explicit_binary(QS, *FIRST, 0.7, 0., x, y)[:2], rtol=1e-10)
    # A Langmuir isotherm of capacity 2 Q* and affinity b is the quadratic isotherm with b_1 = 2 b, b_2 = b**2.
    langmuir = IASTModel([PureIsotherm("L", (2. * QS, 0.6)), Quadratic(QS, *SECOND)])
    for state in STATES:
        np.testing.assert_allclose(explicit_binary(QS, (1.2, 0.36), SECOND, *state)[:2],
                                   langmuir.state(state)["n"], rtol=1e-10)


def test_figure_1_of_the_paper():
    # 1:1 mixtures of Fig. 1, read from the figure (squares: gas 2, circles: gas 1) at C = 0.5, 1 and 2 g/l.
    readings = {0.5: (2.74, 3.76), 1.0: (3.54, 4.64), 2.0: (4.02, 5.08)}
    for c, read in readings.items():
        np.testing.assert_allclose(explicit_binary(QS, FIRST, SECOND, c, c)[:2], read, atol=0.06)


def test_pure_henry_and_identical_gas_limits():
    model = ExplicitQuadratic(QS, (FIRST, SECOND), WINDOWS)
    for f in (1e-4, 0.7, 30.):
        assert model([f, 0.])[:2] == pytest.approx((quadratic(f, QS, FIRST), 0.), rel=1e-12)
        assert model([0., f])[:2] == pytest.approx((0., quadratic(f, QS, SECOND)), rel=1e-12)
    assert model([0., 0.])[:2] == (0., 0.)
    q1, q2, _ = model([2e-9, 3e-9])
    assert q1 / 2e-9 == pytest.approx(QS * FIRST[0], rel=1e-7)
    assert q2 / 3e-9 == pytest.approx(QS * SECOND[0], rel=1e-7)
    same = ExplicitQuadratic(QS, (FIRST, FIRST), WINDOWS)
    for f1, f2 in ([0.3, 0.9], [4., 1e-6]):
        np.testing.assert_allclose(same([f1, f2])[:2], np.array([f1, f2]) / (f1 + f2)
                                   * quadratic(f1 + f2, QS, FIRST), rtol=1e-11)


def test_component_order_and_reciprocity():
    model = ExplicitQuadratic(QS, (FIRST, SECOND), WINDOWS)
    swapped = ExplicitQuadratic(QS, (SECOND, FIRST), WINDOWS)
    for f in STATES:
        np.testing.assert_allclose(swapped(f[::-1])[:2][::-1], model(f)[:2], rtol=1e-12)
        d12, d21 = reciprocity(model, f)
        assert d12 == pytest.approx(d21, rel=1e-6, abs=1e-10)


def test_fit_recovers_parameters_and_trains():
    capacity, pairs = 2.0, ((1.5, 0.9), (0.7, 0.05))
    pure = [(PRESSURES, quadratic(PRESSURES, capacity, pair)) for pair in pairs]
    fitted, fitted_pairs, cost = fit_pair(pure)
    assert fitted == pytest.approx(capacity, rel=1e-6)
    np.testing.assert_allclose(fitted_pairs, pairs, rtol=1e-5)
    assert cost < 1e-16
    predict = train("IAST_explicit_IFS", pure)
    state = np.array([0.6, 1.9])
    np.testing.assert_allclose(predict(state)[:2], explicit_binary(capacity, *pairs, *state)[:2], rtol=1e-6)
    assert not predict(state)[2]
    assert predict([25., 25.])[2]
    np.testing.assert_allclose(train("IAST_explicit_IFS", pure[::-1])(state[::-1])[:2][::-1],
                               predict(state)[:2], rtol=1e-6)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_pair([([1., 2., 3.], [.3, .5, .6]), (PRESSURES, PRESSURES)])
    with pytest.raises(ValueError, match="Two pure"):
        fit_pair([(PRESSURES, PRESSURES)])
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    with pytest.raises(ValueError, match="b_i2 >= 0"):
        ExplicitQuadratic(QS, ((1., -0.1), SECOND), WINDOWS)
    with pytest.raises(ValueError, match="nonnegative"):
        ExplicitQuadratic(QS, (FIRST, SECOND), WINDOWS)([-1., 1.])
