import numpy as np
import pytest

from mixture_isotherms.multilayer.huttig import FORMS, HuttigMixture, fit_huttig, huttig_loading, train

PRESSURES = np.geomspace(2e-3, 20., 30)
WINDOWS = np.array([[2e-3, 20.], [2e-3, 20.]])
# Rows are (q_m, a, b).
PARAMETERS = np.array([[2.5, 1.8, 0.03], [3.4, 0.25, 0.08]])
WORKFLOWS = sorted(FORMS)


def model(workflow, parameters=PARAMETERS):
    return HuttigMixture(parameters, WINDOWS, FORMS[workflow])


def pure_pair(parameters=PARAMETERS):
    return [(PRESSURES, huttig_loading(PRESSURES, *row)) for row in parameters]


def layer_coverages(f, first, higher, layers):
    """Eqs 7 to 9 of Jabłoński and Paderewski (1981), one row for each layer."""
    lower, upper = first * f, higher * f
    a, b = lower.sum(), upper.sum()
    rows = [lower / (1. + a)]                                                       # eq 7
    for m in range(2, layers + 1):
        rows.append(a / (1. + a) * (b / (1. + b)) ** (m - 2) * upper / (1. + b))    # eqs 8 and 9
    return np.array(rows)


def test_layerwise_form_is_the_sum_of_the_printed_layers():
    f = np.array([0.7, 2.2])
    layers = layer_coverages(f, PARAMETERS[:, 1], PARAMETERS[:, 2], 400)
    # Eq 10 with m = 400 layers. The ratio of the series is B / (1 + B) = 0.16.
    np.testing.assert_allclose(model("Huttig_layerwise").coverage(f), layers.sum(axis=0), rtol=1e-13)
    # Eq 3: a_i,2 p_i (sum theta_1 - sum theta_2) = theta_i,2.
    np.testing.assert_allclose(PARAMETERS[:, 2] * f * (layers[0].sum() - layers[1].sum()), layers[1], rtol=1e-13)


def test_first_layer_form_is_eq_13_and_keeps_the_total_coverage():
    f = np.array([0.7, 2.2])
    first, higher = PARAMETERS[:, 1], PARAMETERS[:, 2]
    printed = first * f * (1. + higher @ f) / (1. + first @ f)                      # eq 13
    np.testing.assert_allclose(model("Huttig_mixture").coverage(f), printed, rtol=1e-14)
    # Eq 12: the composition of the first layer with the total coverage of eq 11.
    layerwise = model("Huttig_layerwise").coverage(f)
    np.testing.assert_allclose(printed, first * f / (first @ f) * layerwise.sum(), rtol=1e-13)
    assert abs(printed[0] - layerwise[0]) > 1e-3


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_pure_and_henry_limits(workflow):
    mixture = model(workflow)
    assert mixture([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.9
        out = mixture(f)
        assert out[i] == pytest.approx(huttig_loading(0.9, *PARAMETERS[i]), rel=1e-13)       # eq 1
        assert out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert mixture(f)[i] == pytest.approx(out[i], rel=1e-9)
    low = np.array([1e-9, 3e-9])
    np.testing.assert_allclose(mixture(low)[:2], PARAMETERS[:, 0] * PARAMETERS[:, 1] * low, rtol=1e-7)


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_identical_gases_and_component_order(workflow):
    twin = model(workflow, np.array([PARAMETERS[0], PARAMETERS[0]]))
    shared = huttig_loading(1.2, *PARAMETERS[0])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * shared, rtol=1e-13)
    swapped = model(workflow, PARAMETERS[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model(workflow)([0.6, 2.])[:2], rtol=1e-13)


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_reciprocity_needs_proportional_constants(workflow):
    def cross_slopes(parameters):
        mixture, f, step = model(workflow, parameters), np.array([1.2, 3.5]), 1e-5
        up, down = np.exp(step), np.exp(-step)
        d12 = (mixture([f[0], f[1] * up])[0] - mixture([f[0], f[1] * down])[0]) / (2 * step)
        d21 = (mixture([f[0] * up, f[1]])[1] - mixture([f[0] * down, f[1]])[1]) / (2 * step)
        return d12, d21

    # One capacity and b_i / a_i equal for the two gases: the cross slopes are equal.
    d12, d21 = cross_slopes(np.array([[2.5, 1.8, 0.09], [2.5, 0.4, 0.02]]))
    assert d12 == pytest.approx(d21, rel=1e-6)
    # The general case is not reciprocal. The paper makes no claim of thermodynamic consistency.
    d12, d21 = cross_slopes(PARAMETERS)
    assert abs(d12 - d21) > 1e-3 * abs(d12)


def test_fit_recovers_parameters_and_the_langmuir_case():
    for row in PARAMETERS:
        np.testing.assert_allclose(fit_huttig(PRESSURES, huttig_loading(PRESSURES, *row)), row, rtol=1e-6)
    capacity, first, higher = fit_huttig(PRESSURES, huttig_loading(PRESSURES, 3.0, 0.7, 0.))
    np.testing.assert_allclose((capacity, first), (3.0, 0.7), rtol=1e-6)
    assert higher == pytest.approx(0., abs=1e-9)


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_training_reproduces_the_mixture_and_flags_extrapolation(workflow):
    trained = train(workflow, pure_pair())
    np.testing.assert_allclose(trained.parameters, PARAMETERS, rtol=1e-6)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model(workflow)([0.6, 2.])[:2], rtol=1e-6)
    assert not trained([0.6, 2.])[2]
    assert trained([0.6, 30.])[2]
    reverse = train(workflow, pure_pair()[::-1])
    np.testing.assert_allclose(reverse([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2], rtol=1e-6)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="Unknown"):
        train("Huttig", pure_pair())
    with pytest.raises(ValueError, match="four distinct"):
        train("Huttig_mixture", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pure_pair()[1]])
    with pytest.raises(ValueError, match="does not identify"):
        train("Huttig_mixture", [(PRESSURES, 0.2 * PRESSURES), pure_pair()[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        model("Huttig_mixture")([0.2, -0.1])
    with pytest.raises(ValueError, match="q_m > 0"):
        HuttigMixture(np.array([[2.5, 1.8, -0.1], [3.4, 0.25, 0.08]]), WINDOWS)
