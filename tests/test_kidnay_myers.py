import math

import numpy as np
import pytest
from scipy.optimize import brentq

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.equal_loading.kidnay_myers import DualSite, EqualLoading, train

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
FIRST = DualSite((2.0, 3.0, 1.5, 0.2))
# The first isotherm after a shift by a factor of five along the pressure axis.
SHIFTED = DualSite((2.0, 0.6, 1.5, 0.04))
# An isotherm of another shape and another capacity.
OTHER = DualSite((1.2, 1.0, 2.5, 0.05))


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def inverse(gas, loading):
    """P0(n) from the pure-component isotherm by a bracketed root, without the closed form of the module."""
    return math.exp(brentq(lambda u: gas.loading(math.exp(u)) - loading, -40., 40., xtol=1e-14, rtol=1e-14))


def test_solution_satisfies_the_printed_equations_3_to_9():
    gases = (FIRST, OTHER)
    model = EqualLoading(gases, WINDOWS)
    for f in (np.array([0.6, 1.9]), np.array([5., 0.1]), np.array([0.1, 8.]), np.array([1e-4, 3e-4])):
        n1, n2, _ = model(f)
        total = n1 + n2
        x1 = n1 / total                                                          # eq 8
        assert n2 == pytest.approx((1. - x1) * total, rel=1e-12)                 # eq 9
        reference = [inverse(gas, total) for gas in gases]                       # eqs 5 to 7
        assert f[0] == pytest.approx(reference[0] * x1, rel=1e-9)                # eq 3
        assert f[1] == pytest.approx(reference[1] * (1. - x1), rel=1e-9)         # eq 4
        # Step 1 of the procedure: n_t lies between the pure-component loadings at the total pressure.
        low, high = sorted(gas.loading(f.sum()) for gas in gases)
        assert low <= total <= high
        for gas, pressure in zip(gases, reference):
            assert 1. / gas.reciprocal_fugacity(total) == pytest.approx(pressure, rel=1e-9)


def test_equal_to_iast_for_isotherms_that_coincide_after_a_shift_of_log_pressure():
    model = EqualLoading((FIRST, SHIFTED), WINDOWS)
    reference = IASTModel([PureIsotherm("DSL", gas.parameters) for gas in (FIRST, SHIFTED)])
    for state in ([0.6, 1.9], [5., 0.1], [0.02, 15.], [1e-6, 1e-6]):
        np.testing.assert_allclose(model(state)[:2], reference.state(state)["n"], rtol=1e-8)
    # The method is thermodynamically consistent in this case (statement of the paper).
    d12, d21 = reciprocity(model, [0.6, 1.9])
    assert d12 == pytest.approx(d21, rel=1e-6)
    # Langmuir isotherms of equal capacity: the extended Langmuir equation.
    langmuir = EqualLoading((DualSite((3., 2., 0., 1.)), DualSite((3., 0.3, 0., 1.))), WINDOWS)
    f = np.array([0.7, 2.2])
    weight = np.array([2., 0.3]) * f
    np.testing.assert_allclose(langmuir(f)[:2], 3. * weight / (1. + weight.sum()), rtol=1e-12)


def test_different_from_iast_and_not_reciprocal_for_other_isotherms():
    model = EqualLoading((FIRST, OTHER), WINDOWS)
    reference = IASTModel([PureIsotherm("DSL", gas.parameters) for gas in (FIRST, OTHER)])
    state = [0.6, 1.9]
    assert model(state)[0] != pytest.approx(reference.state(state)["n"][0], rel=0.05)
    # The Gibbs adsorption equation does not hold. This is the result that the paper states for
    # isotherms that do not coincide after a shift. The model is kept as the paper gives it.
    d12, d21 = reciprocity(model, [2., 6.])
    assert d12 != pytest.approx(d21, rel=0.2)
    # Langmuir isotherms of different capacity m_i, from eqs 3 to 9 by hand:
    # n_t = sum(b_i f_i m_i) / (1 + sum(b_i f_i)) and n_i = b_i f_i (m_i - n_t).
    # State of Table 1 of Frey and Rodrigues (1994), where IAST gives 1.449 and 0.899.
    langmuir = EqualLoading((DualSite((4., 1., 0., 1.)), DualSite((3., 1., 0., 1.))), WINDOWS)
    np.testing.assert_allclose(langmuir([1., 1.])[:2], (4. - 7. / 3., 3. - 7. / 3.), rtol=1e-12)


def test_gas_with_a_capacity_below_the_total_loading_has_no_loading():
    langmuir = EqualLoading((DualSite((4., 1., 0., 1.)), DualSite((3., 1., 0., 1.))), WINDOWS)
    # n_t = 4 * 15 / 16 = 3.75 is above the capacity 3 of gas 2: P0_2 is infinite and x_2 = 0.
    n1, n2, outside = langmuir([15., 2.])
    assert (n1, n2, outside) == (pytest.approx(3.75), 0., True)


def test_limits():
    gases = (FIRST, OTHER)
    model = EqualLoading(gases, WINDOWS)
    assert model([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = model(f)
        assert out[i] == pytest.approx(gases[i].loading(0.8), rel=1e-12)
        assert out[1 - i] == 0. and not out[2]
        f[1 - i] = 1e-13
        assert model(f)[i] == pytest.approx(out[i], rel=1e-9)
    # Henry limit.
    henry = np.array([gas.parameters[0] * gas.parameters[1] + gas.parameters[2] * gas.parameters[3] for gas in gases])
    np.testing.assert_allclose(model([2e-8, 3e-8])[:2], henry * [2e-8, 3e-8], rtol=1e-6)
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = EqualLoading((FIRST, FIRST), WINDOWS)
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * FIRST.loading(1.2), rtol=1e-12)
    # Component order.
    swapped = EqualLoading(gases[::-1], WINDOWS[::-1])
    np.testing.assert_allclose(swapped([1.9, 0.6])[:2][::-1], model([0.6, 1.9])[:2], rtol=1e-12)
    # The flag reports a pure reference fugacity outside the fitted range.
    assert not model([0.6, 1.9])[2] and model([15., 15.])[2] and model([30., 0.])[2]


def test_closed_form_of_the_inverse_isotherm():
    for gas in (FIRST, OTHER, DualSite((3., 2., 0., 1.))):
        for pressure in (1e-7, 0.03, 1., 40., 1e5):
            assert gas.reciprocal_fugacity(gas.loading(pressure)) == pytest.approx(1. / pressure, rel=1e-9)
        assert gas.reciprocal_fugacity(gas.capacity) == 0. and gas.reciprocal_fugacity(2. * gas.capacity) == 0.


def test_training_recovers_parameters():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in (FIRST, OTHER)]
    trained = train("KidnayMyers", pure)
    for fitted, gas in zip(trained.isotherms, (FIRST, OTHER)):
        np.testing.assert_allclose(fitted.parameters, gas.parameters, rtol=1e-5)
    exact = EqualLoading((FIRST, OTHER), WINDOWS)
    np.testing.assert_allclose(trained([0.6, 1.9])[:2], exact([0.6, 1.9])[:2], rtol=1e-6)
    np.testing.assert_allclose(train("KidnayMyers", pure[::-1])([1.9, 0.6])[:2][::-1], trained([0.6, 1.9])[:2],
                               rtol=1e-8)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        train("KidnayMyers", [(np.array([1., 2., 3.]), np.array([.3, .5, .6]))] * 2)
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("KidnayMyers", [(PRESSURES, FIRST.loading(PRESSURES))])
    with pytest.raises(ValueError, match="Unknown"):
        train("Kidnay", [])
    with pytest.raises(ValueError, match="nonnegative"):
        EqualLoading((FIRST, OTHER), WINDOWS)([0.2, -0.1])
    with pytest.raises(ValueError, match="q_a > 0"):
        DualSite((1., -1., 0., 1.))
