import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.langmuir.heterogeneous import AHEL
from mixture_isotherms.langmuir.marczewski import MatchedUnilan, matched_coverage, pure_isotherms, train
from mixture_isotherms.adsorbed_solution.unilan import Unilan

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# Rows are (m, c, s) of the UNILAN isotherm.
PARAMETERS = np.array([[2.2, 0.8, 3.0], [3.1, 4.0, 1.2]])


def model(parameters=PARAMETERS):
    return MatchedUnilan(parameters, WINDOWS)


def printed_coverage(f, parameters, gas):
    """Eq 11 of Marczewski et al. (1989) by adaptive quadrature over F, with z_i(F) = s_i (2 F - 1)."""
    _, centre, width = parameters.T

    def integrand(fraction):
        local = f / centre * np.exp(width * (2. * fraction - 1.))        # Kbar_j p_j exp[z_j(F)]
        return local[gas] / (1. + local.sum())

    return quad(integrand, 0., 1., epsabs=1e-14, epsrel=1e-13, limit=400)[0]


@pytest.mark.parametrize("f", [(0.7, 2.2), (1e-4, 3.), (15., 0.02), (300., 800.)])
def test_coverage_is_the_printed_integral(f):
    f = np.array(f)
    expected = [printed_coverage(f, PARAMETERS, gas) for gas in range(2)]
    np.testing.assert_allclose(model().coverage(f), expected, rtol=1e-11)


def test_wide_distributions_keep_the_accuracy_of_the_quadrature():
    parameters = np.array([[2.2, 0.8, 14.5], [3.1, 4.0, 0.]])
    f = np.array([0.7, 2.2])
    expected = [printed_coverage(f, parameters, gas) for gas in range(2)]
    np.testing.assert_allclose(model(parameters).coverage(f), expected, rtol=1e-10)


def test_pure_and_henry_limits():
    mixture = model()
    assert mixture([0., 0.]) == (0., 0., False)
    for i in range(2):
        gas = Unilan(*PARAMETERS[i])
        for value in (1e-5, 0.9, 400.):
            f = np.zeros(2)
            f[i] = value
            out = mixture(f)
            assert out[i] == pytest.approx(gas.loading(value), rel=1e-12)
            assert out[1 - i] == 0.
            f[1 - i] = 1e-14
            assert mixture(f)[i] == pytest.approx(out[i], rel=1e-9)
    low = np.array([1e-9, 3e-9])
    capacity, centre, width = PARAMETERS.T
    np.testing.assert_allclose(mixture(low)[:2], capacity * np.sinh(width) / (width * centre) * low, rtol=1e-6)


def test_equal_widths_give_the_analytic_shared_width_equation():
    parameters = np.array([[2.2, 0.8, 2.4], [3.1, 4.0, 2.4]])
    f = np.array([0.7, 2.2])
    analytic = AHEL(parameters[:, 0], 1. / parameters[:, 1], 2.4, WINDOWS)(f)
    np.testing.assert_allclose(model(parameters)(f)[:2], analytic[:2], rtol=1e-12)
    # Different widths give a different mixture from the shared-width equation and from IAST of the same fits.
    matched = np.array(model()(f)[:2])
    shared = np.array(AHEL(PARAMETERS[:, 0], 1. / PARAMETERS[:, 1], 2.1, WINDOWS)(f)[:2])
    ideal = IASTModel(pure_isotherms(model())).state(f)["n"]
    assert np.abs(matched - shared).max() > 1e-2
    assert np.abs(matched - ideal).max() > 1e-2


def test_zero_widths_give_the_langmuir_mixture():
    parameters = np.array([[2.2, 0.8, 0.], [3.1, 4.0, 0.]])
    f = np.array([0.7, 2.2])
    activity = f / parameters[:, 1]
    np.testing.assert_allclose(model(parameters)(f)[:2], parameters[:, 0] * activity / (1. + activity.sum()),
                               rtol=1e-13)


def test_identical_gases_and_component_order():
    twin = model(np.array([PARAMETERS[0], PARAMETERS[0]]))
    shared = Unilan(*PARAMETERS[0]).loading(1.2)
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * shared, rtol=1e-12)
    swapped = model(PARAMETERS[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model()([0.6, 2.])[:2], rtol=1e-13)


def test_reciprocity_holds_with_one_capacity():
    def cross_slopes(parameters):
        mixture, f, step = model(parameters), np.array([1.2, 3.5]), 1e-5
        up, down = math.exp(step), math.exp(-step)
        d12 = (mixture([f[0], f[1] * up])[0] - mixture([f[0], f[1] * down])[0]) / (2 * step)
        d21 = (mixture([f[0] * up, f[1]])[1] - mixture([f[0] * down, f[1]])[1]) / (2 * step)
        return d12, d21

    # Each site is a Langmuir mixture, so the cross slopes are equal if the gases share the capacity.
    d12, d21 = cross_slopes(np.array([[2.6, 0.8, 3.0], [2.6, 4.0, 1.2]]))
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0
    # With the capacities of two independent pure-component fits they differ by the ratio of the capacities.
    d12, d21 = cross_slopes(PARAMETERS)
    assert d12 / d21 == pytest.approx(PARAMETERS[0, 0] / PARAMETERS[1, 0], rel=1e-6)


def test_saturation_and_empty_surface():
    # The total coverage stays below one and approaches it at high pressure.
    coverage = model().coverage(np.array([500., 500.]))
    assert coverage.sum() < 1.
    assert coverage.sum() == pytest.approx(1., abs=2e-2)
    np.testing.assert_allclose(matched_coverage(np.array([-np.inf, -np.inf]), np.array([3., 1.])), 0.)


def test_training_recovers_parameters_and_flags_extrapolation():
    pure = [(PRESSURES, Unilan(*row).loading(PRESSURES)) for row in PARAMETERS]
    trained = train("HEL_matched_U", pure)
    np.testing.assert_allclose(trained.parameters, PARAMETERS, rtol=1e-5)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model()([0.6, 2.])[:2], rtol=1e-6)
    assert not trained([0.6, 2.])[2]
    assert trained([0.6, 30.])[2]
    reverse = train("HEL_matched_U", pure[::-1])
    np.testing.assert_allclose(reverse([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2], rtol=1e-6)


def test_bad_input_is_rejected():
    pure = [(PRESSURES, Unilan(*row).loading(PRESSURES)) for row in PARAMETERS]
    with pytest.raises(ValueError, match="Unknown"):
        train("HEL_matched", pure)
    with pytest.raises(ValueError, match="Two pure"):
        train("HEL_matched_U", pure[:1])
    with pytest.raises(ValueError, match="Four distinct"):
        train("HEL_matched_U", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pure[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, -0.1])
    with pytest.raises(ValueError, match="m > 0"):
        MatchedUnilan(np.array([[2.2, 0.8, -1.], [3.1, 4.0, 1.2]]), WINDOWS)
