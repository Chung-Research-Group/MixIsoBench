import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from mixture_isotherms.lattice import vacancy
from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.kaul import VacancyIsotherm, _correction, fit_vacancy_pair, train

PRESSURES = np.geomspace(1e-3, 20., 25)
# (n_inf mol/kg, b mol/kg/bar, L_1v, L_v1) of two gases.
GASES = [VacancyIsotherm(3.0, 4.0, 0.6, 1.8), VacancyIsotherm(4.5, 0.9, 1.5, 0.7)]


def printed_fugacity(theta, n_inf, b, l_1v, l_v1):
    """Eq 4 of Kaul (1984), term by term."""
    return (n_inf / b * theta / (1. - theta) * (l_1v * (1. - (1. - l_v1) * theta) / (l_1v + (1. - l_1v) * theta))
            * math.exp(-l_v1 * (1. - l_v1) * theta / (1. - (1. - l_v1) * theta)
                       - (1. - l_1v) * theta / (l_1v + (1. - l_1v) * theta)))


def test_pure_isotherm_is_the_printed_equation():
    for gas in GASES:
        for theta in (1e-6, 0.1, 0.5, 0.9, 0.999):
            fugacity = printed_fugacity(theta, gas.capacity, gas.henry, gas.lambda_1v, gas.lambda_v1)
            assert gas.loading(fugacity) == pytest.approx(gas.capacity * theta, rel=1e-11)
            assert math.exp(gas.log_fugacity(theta)) == pytest.approx(fugacity, rel=1e-12)


def test_closed_forms_agree_with_quadrature_and_differences():
    def loading_at_log(v, gas):
        return gas.loading(math.exp(v))

    for gas in GASES:
        for fugacity in (1e-6, 0.05, 2.0, 500.0):
            loading, slope, potential = gas.evaluate_log(math.log(fugacity))
            integral = quad(loading_at_log, math.log(fugacity) - 60., math.log(fugacity), args=(gas,),
                            epsabs=1e-13, epsrel=1e-12, limit=400)[0]
            step = 1e-6
            difference = (gas.loading(fugacity * math.exp(step)) - gas.loading(fugacity * math.exp(-step))) / (2 * step)
            assert loading == pytest.approx(gas.loading(fugacity), rel=1e-13)
            assert potential == pytest.approx(integral, rel=1e-9)
            assert slope == pytest.approx(difference, rel=1e-6)
            assert gas.spreading_pressure(fugacity) == potential


def test_henry_limit_saturation_and_langmuir_form():
    gas = GASES[0]
    assert gas.loading(1e-10) / 1e-10 == pytest.approx(gas.henry, rel=1e-6)
    assert gas.loading(1e14) == pytest.approx(gas.capacity, rel=1e-6)
    assert gas.evaluate_log(-math.inf) == (0., 0., 0.)
    # Unit Wilson parameters: the Langmuir isotherm with affinity b / n_inf.
    langmuir = PureIsotherm("L", (3.0, 4.0 / 3.0))
    ideal = VacancyIsotherm(3.0, 4.0, 1., 1.)
    for fugacity in (0.01, 0.7, 30.):
        np.testing.assert_allclose(ideal.evaluate_log(math.log(fugacity)), langmuir.evaluate_log(math.log(fugacity)),
                                   rtol=1e-10)


def test_isotherm_increases_for_all_wilson_parameters_of_the_fit():
    theta = expit(np.linspace(-40., 40., 2001))
    for l_1v in np.exp(np.linspace(-4., 4., 17)):
        for l_v1 in np.exp(np.linspace(-4., 4., 17)):
            slope = _correction(theta, l_1v, l_v1)[1]
            assert np.all(1. + theta * (1. - theta) * slope > 1e-3)


def iast_by_hand(gases, fugacities):
    """Eqs 5 to 8 of Kaul: f_i = x_i f_i0 with equal spreading pressures; 1/n = sum of x_i / n_i(f_i0)."""
    def miss(z):
        x = expit(z)
        return gases[0].spreading_pressure(fugacities[0] / x) - gases[1].spreading_pressure(fugacities[1] / (1. - x))
    x = expit(brentq(miss, -30., 30., xtol=1e-14))
    fractions = np.array([x, 1. - x])
    reference = [gas.loading(f / v) for gas, f, v in zip(gases, fugacities, fractions)]
    return fractions / np.sum(fractions / reference)


def test_mixture_is_iast_of_the_fitted_isotherms():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    predict = train("IAST_VSM", pure)
    state = np.array([0.6, 1.9])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), iast_by_hand(GASES, state), rtol=1e-5)
    np.testing.assert_allclose((q1, q2), IASTModel(GASES).state(state)["n"], rtol=1e-5)
    assert not outside
    assert predict([15., 15.])[2]
    # Pure limit, and no adsorption at zero fugacity.
    assert predict([0., 0.])[:2] == (0., 0.)
    assert predict([0.8, 0.])[0] == pytest.approx(GASES[0].loading(0.8), rel=1e-6)
    assert predict([0.8, 1e-13])[0] == pytest.approx(GASES[0].loading(0.8), rel=1e-6)
    # Henry limit of the mixture.
    np.testing.assert_allclose(predict([2e-9, 5e-9])[:2], [4.0 * 2e-9, 0.9 * 5e-9], rtol=1e-4)
    # Identical gases share the loading of the pure-component isotherm at the total fugacity.
    same = train("IAST_VSM", [pure[0], pure[0]])
    np.testing.assert_allclose(same([0.3, 0.9])[:2], np.array([0.25, 0.75]) * GASES[0].loading(1.2), rtol=1e-6)
    np.testing.assert_allclose(train("IAST_VSM", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-6)


def test_gibbs_adsorption_reciprocity():
    model = IASTModel(GASES)
    f = np.array([1.2, 3.5])
    step = 1e-5
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0


def test_fit_recovers_generated_isotherms():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    fitted, ranges = fit_vacancy_pair(pure)
    for gas, truth in zip(fitted, GASES):
        np.testing.assert_allclose((gas.capacity, gas.henry, gas.lambda_1v, gas.lambda_v1),
                                   (truth.capacity, truth.henry, truth.lambda_1v, truth.lambda_v1), rtol=1e-4)
        np.testing.assert_allclose(gas.loading(PRESSURES), truth.loading(PRESSURES), rtol=1e-7)
    np.testing.assert_allclose(ranges, [[1e-3, 20.], [1e-3, 20.]])


def test_vacancy_solution_model_of_the_paper_is_the_registered_workflow():
    # Eqs 9 to 12 of Kaul with unit Wilson parameters between the gases, at a state that VST_Wilson_original solves.
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    registered = vacancy.train("VST_Wilson_original", pure)
    capacity, henry, l_iv, l_vi = np.asarray(registered.parameters).T
    for fugacities in ([0.6, 1.9], [0.05, 8.], [5., 0.3]):
        loading = np.array(registered(fugacities)[:2])
        total = loading.sum()
        x = loading / total
        limit = x @ capacity                                                # eq 11
        theta = total / limit
        solution = np.r_[x * theta, 1. - theta]                             # gas 1, gas 2, vacancy
        wilson = np.ones((3, 3))
        wilson[:2, 2], wilson[2, :2] = l_iv, l_vi
        # Eq 10 for the two gases and the vacancy.
        log_gamma = 1. - np.log(wilson @ solution) - (solution / (wilson @ solution)) @ wilson
        for i in range(2):
            spreading = -(1. + (limit - capacity[i]) / total) * (log_gamma[2] + math.log(1. - theta))   # eq 12
            partial = (math.exp(log_gamma[i]) * x[i] * total * capacity[i] * l_iv[i] / (limit * henry[i])
                       * math.exp(l_vi[i] - 1.) * math.exp(spreading))                                   # eq 9
            assert partial == pytest.approx(fugacities[i], rel=1e-8)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="positive, finite"):
        VacancyIsotherm(1., 1., -1., 1.)
    with pytest.raises(ValueError, match="nonnegative"):
        GASES[0].loading(-1.)
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("IAST_VSM", [(PRESSURES, PRESSURES)])
    with pytest.raises(ValueError, match="4 distinct"):
        train("IAST_VSM", [(np.array([1., 2., 3.]), np.array([.3, .5, .6]))] * 2)
    predict = train("IAST_VSM", [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES])
    with pytest.raises(ValueError, match="nonnegative"):
        predict([0.2, -0.1])
