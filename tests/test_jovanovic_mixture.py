import math

import numpy as np
import pytest
from scipy.special import exp1

from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.langmuir.jovanovic_mixture import FORMS, JovanovicMixture, fit_jovanovic, jovanovic_loading, train

PRESSURES = np.geomspace(2e-3, 20., 30)
WINDOWS = np.array([[2e-3, 20.], [2e-3, 20.]])
# Rows are (q_m, a, b).
MONOLAYER = np.array([[2.5, 1.8, 0.], [3.4, 0.25, 0.]])
MULTILAYER = np.array([[2.5, 1.8, 0.01], [3.4, 0.25, 0.04]])
CASES = [("Jovanovic_mixture", MONOLAYER), ("Jovanovic_multilayer", MULTILAYER)]


def model(parameters):
    return JovanovicMixture(parameters, WINDOWS)


class JovanovicPure:
    """Pure Jovanović isotherm for the IAST solver: loading, slope in ln f and the integral of loading d(ln f)."""

    def __init__(self, capacity, affinity):
        self.capacity, self.affinity = capacity, affinity

    def evaluate_log(self, logf):
        if logf == -math.inf:
            return 0., 0., 0.
        u = self.affinity * math.exp(logf)
        # Integral of (1 - exp(-t)) / t from 0 to u = E1(u) + ln(u) + Euler constant.
        return (self.capacity * -math.expm1(-u), self.capacity * u * math.exp(-u),
                self.capacity * (float(exp1(u)) + math.log(u) + np.euler_gamma))


def test_coverage_is_the_printed_equations():
    f = np.array([0.7, 2.2])
    first, higher = MULTILAYER[:, 1], MULTILAYER[:, 2]
    total = first @ f
    eq10 = first * f / total * (1. - math.exp(-total))
    np.testing.assert_allclose(model(MONOLAYER).coverage(f), eq10, rtol=1e-14)
    assert model(MONOLAYER).coverage(f).sum() == pytest.approx(1. - math.exp(-total), rel=1e-14)            # eq 9
    np.testing.assert_allclose(model(MULTILAYER).coverage(f), eq10 * math.exp(higher @ f), rtol=1e-14)      # eq 14


@pytest.mark.parametrize("workflow, parameters", CASES)
def test_pure_and_henry_limits(workflow, parameters):
    mixture = model(parameters)
    assert mixture([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.9
        out = mixture(f)
        assert out[i] == pytest.approx(jovanovic_loading(0.9, *parameters[i]), rel=1e-13)                 # eqs 1, 2
        assert out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert mixture(f)[i] == pytest.approx(out[i], rel=1e-9)
    low = np.array([1e-9, 3e-9])
    np.testing.assert_allclose(mixture(low)[:2], parameters[:, 0] * parameters[:, 1] * low, rtol=1e-7)


@pytest.mark.parametrize("workflow, parameters", CASES)
def test_identical_gases_and_component_order(workflow, parameters):
    twin = model(np.array([parameters[0], parameters[0]]))
    shared = jovanovic_loading(1.2, *parameters[0])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * shared, rtol=1e-13)
    swapped = model(parameters[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model(parameters)([0.6, 2.])[:2], rtol=1e-13)


def test_monolayer_form_with_one_capacity_is_iast_and_reciprocal():
    parameters = np.array([[2.9, 1.8, 0.], [2.9, 0.25, 0.]])
    mixture, f, step = model(parameters), np.array([1.2, 3.5]), 1e-5
    ideal = IASTModel([JovanovicPure(row[0], row[1]) for row in parameters]).state(f)["n"]
    np.testing.assert_allclose(mixture(f)[:2], ideal, rtol=1e-9)
    up, down = math.exp(step), math.exp(-step)
    d12 = (mixture([f[0], f[1] * up])[0] - mixture([f[0], f[1] * down])[0]) / (2 * step)
    d21 = (mixture([f[0] * up, f[1]])[1] - mixture([f[0] * down, f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)
    # Two different capacities: eq 10 is no longer IAST of the pure-component isotherms.
    free = np.array(model(MONOLAYER)(f)[:2])
    ideal = IASTModel([JovanovicPure(row[0], row[1]) for row in MONOLAYER]).state(f)["n"]
    assert np.abs(free - ideal).max() > 1e-2


def test_fit_recovers_parameters():
    for row in MONOLAYER:
        np.testing.assert_allclose(fit_jovanovic(PRESSURES, jovanovic_loading(PRESSURES, *row), False), row,
                                   rtol=1e-6, atol=1e-12)
    for row in MULTILAYER:
        np.testing.assert_allclose(fit_jovanovic(PRESSURES, jovanovic_loading(PRESSURES, *row), True), row, rtol=1e-5)
    # Monolayer data in the multilayer fit give b = 0.
    capacity, first, higher = fit_jovanovic(PRESSURES, jovanovic_loading(PRESSURES, *MONOLAYER[0]), True)
    np.testing.assert_allclose((capacity, first), MONOLAYER[0, :2], rtol=1e-6)
    assert higher == pytest.approx(0., abs=1e-9)


@pytest.mark.parametrize("workflow, parameters", CASES)
def test_training_reproduces_the_mixture_and_flags_extrapolation(workflow, parameters):
    pure = [(PRESSURES, jovanovic_loading(PRESSURES, *row)) for row in parameters]
    trained = train(workflow, pure)
    np.testing.assert_allclose(trained.parameters, parameters, rtol=1e-5, atol=1e-12)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model(parameters)([0.6, 2.])[:2], rtol=1e-6)
    assert not trained([0.6, 2.])[2]
    assert trained([0.6, 30.])[2]
    reverse = train(workflow, pure[::-1])
    np.testing.assert_allclose(reverse([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2], rtol=1e-6)


def test_bad_input_is_rejected():
    pure = [(PRESSURES, jovanovic_loading(PRESSURES, *row)) for row in MONOLAYER]
    assert sorted(FORMS) == ["Jovanovic_mixture", "Jovanovic_multilayer"]
    with pytest.raises(ValueError, match="Unknown"):
        train("Jovanovic", pure)
    with pytest.raises(ValueError, match="four distinct"):
        train("Jovanovic_mixture", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pure[1]])
    with pytest.raises(ValueError, match="does not identify"):
        train("Jovanovic_mixture", [(PRESSURES, 0.2 * PRESSURES), pure[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        model(MONOLAYER)([0.2, -0.1])
    with pytest.raises(ValueError, match="q_m > 0"):
        JovanovicMixture(np.array([[2.5, -1.8, 0.], [3.4, 0.25, 0.]]), WINDOWS)
