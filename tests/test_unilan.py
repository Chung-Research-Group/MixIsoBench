import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.unilan import Unilan, fit_unilan, train

PRESSURES = np.geomspace(1e-3, 20., 25)


def test_closed_forms_agree_with_quadrature_and_differences():
    isotherm = Unilan(3.0, 0.4, 2.5)
    for fugacity in (1e-6, 0.05, 2.0, 500.0):
        loading, slope, potential = isotherm.evaluate_log(math.log(fugacity))
        integral = quad(lambda v: isotherm.loading(math.exp(v)), -60., math.log(fugacity),
                        epsabs=1e-13, epsrel=1e-12, limit=400)[0]
        step = 1e-6
        difference = (isotherm.loading(fugacity * math.exp(step))
                      - isotherm.loading(fugacity * math.exp(-step))) / (2 * step)
        assert loading == pytest.approx(isotherm.loading(fugacity), rel=1e-13)
        assert potential == pytest.approx(integral, rel=1e-9)
        assert slope == pytest.approx(difference, rel=1e-6)


def test_henry_limit_and_saturation():
    isotherm = Unilan(3.0, 0.4, 2.5)
    henry = 3.0 * math.sinh(2.5) / (2.5 * 0.4)
    assert isotherm.loading(1e-9) / 1e-9 == pytest.approx(henry, rel=1e-6)
    assert isotherm.loading(1e12) == pytest.approx(3.0, rel=1e-9)


def test_zero_width_is_langmuir_and_the_series_is_continuous():
    langmuir = PureIsotherm("L", (3.0, 1. / 0.4))
    for width in (0., 5e-4):
        values = Unilan(3.0, 0.4, width).evaluate_log(math.log(0.7))
        np.testing.assert_allclose(values, langmuir.evaluate_log(math.log(0.7)), rtol=1e-6)
    below = Unilan(3.0, 0.4, 0.999e-3).evaluate_log(math.log(0.7))
    above = Unilan(3.0, 0.4, 1.001e-3).evaluate_log(math.log(0.7))
    np.testing.assert_allclose(below, above, rtol=1e-8)


def test_fit_recovers_parameters():
    truth = Unilan(2.2, 0.8, 3.0)
    fitted = fit_unilan(PRESSURES, truth.loading(PRESSURES))
    np.testing.assert_allclose((fitted.capacity, fitted.centre, fitted.width), (2.2, 0.8, 3.0), rtol=1e-6)


def test_mixture_is_iast_of_the_fitted_isotherms():
    gases = [Unilan(2.2, 0.8, 3.0), Unilan(3.1, 4.0, 1.2)]
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in gases]
    predict = train("IAST_U", pure)
    state = np.array([0.6, 1.9])
    reference = IASTModel(gases).state(state)
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), reference["n"], rtol=1e-6)
    assert not outside
    assert predict([15., 15.])[2]
    # Identical gases share the loading of the pure-component isotherm at the total fugacity.
    same = train("IAST_U", [pure[0], pure[0]])
    np.testing.assert_allclose(same([0.3, 0.9])[:2], np.array([0.25, 0.75]) * gases[0].loading(1.2), rtol=1e-6)
    np.testing.assert_allclose(train("IAST_U", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-8)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_unilan([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="s >= 0"):
        Unilan(1., 1., -1.)
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
