import math

import numpy as np
import pytest

from mixture_isotherms.surface_eos import EXPONENT, SurfaceEOS, critical_attraction, pure_loading, train

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# (ln k, beta, a): gas 1 has lateral attraction, gas 2 has net repulsion.
PARAMETERS = np.array([[math.log(4.0), 0.2, 0.36], [math.log(0.5), 1. / 3., -0.5]])


def model(m, parameters=PARAMETERS, covolume="geometric"):
    return SurfaceEOS(parameters, WINDOWS, m, covolume)


def test_critical_attraction_of_the_van_der_waals_film():
    assert critical_attraction(1.) == pytest.approx(27. / 4., rel=1e-9)
    assert critical_attraction(1. / 3.) > critical_attraction(1.)


def test_pure_isotherm_is_hill_de_boer_for_m_equal_to_one():
    log_k, beta, a = PARAMETERS[0]
    loading = pure_loading(np.array([0.05, 1., 30.]), log_k, beta, a, 1.)
    coverage = beta * loading
    fugacity = coverage / (1. - coverage) * np.exp(coverage / (1. - coverage) - a * loading) / (beta * math.exp(log_k))
    np.testing.assert_allclose(fugacity, [0.05, 1., 30.], rtol=1e-10)
    for m in EXPONENT.values():
        assert pure_loading(1e-9, log_k, beta, a, m)[0] / 1e-9 == pytest.approx(math.exp(log_k), rel=1e-2 if m < 1 else 1e-6)


@pytest.mark.parametrize("covolume", ["geometric", "arithmetic"])
@pytest.mark.parametrize("m", sorted(EXPONENT.values()))
def test_fugacity_derivatives_and_symmetry(m, covolume):
    surface = model(m, covolume=covolume)
    loading = np.array([0.7, 0.4])
    value, slope = surface.log_fugacity(loading)
    numeric = np.empty((2, 2))
    for j in range(2):
        step = np.zeros(2)
        step[j] = 1e-6
        numeric[:, j] = (surface.log_fugacity(loading + step)[0] - surface.log_fugacity(loading - step)[0]) / 2e-6
    np.testing.assert_allclose(slope, numeric, rtol=1e-7, atol=1e-8)
    np.testing.assert_allclose(slope, slope.T, rtol=1e-13)
    q1, q2, _ = surface(np.exp(value))
    np.testing.assert_allclose((q1, q2), loading, rtol=1e-10)


@pytest.mark.parametrize("m", sorted(EXPONENT.values()))
def test_gibbs_adsorption_reciprocity_of_the_solved_loadings(m):
    surface = model(m)
    f = np.array([1.2, 3.5])
    step = 1e-5
    d12 = (surface([f[0], f[1] * math.exp(step)])[0] - surface([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (surface([f[0] * math.exp(step), f[1]])[1] - surface([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0


@pytest.mark.parametrize("m", sorted(EXPONENT.values()))
def test_limits(m):
    surface = model(m)
    assert surface([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = surface(f)
        assert out[i] == pytest.approx(pure_loading(0.8, *PARAMETERS[i], m)[0], rel=1e-12)
        assert out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert surface(f)[i] == pytest.approx(out[i], rel=1e-9)
    # Two identical gases share the pure loading at the total fugacity.
    twin = model(m, np.array([PARAMETERS[0], PARAMETERS[0]]))
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * pure_loading(1.2, *PARAMETERS[0], m)[0],
                               rtol=1e-9)
    # Component order.
    swapped = model(m, PARAMETERS[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], surface([0.6, 2.])[:2], rtol=1e-10)
    assert surface([30., 1.])[2] and not surface([3., 1.])[2]


def test_no_attraction_and_equal_covolume_reduce_to_one_explicit_isotherm():
    # With a = 0 and equal covolumes the film is an ideal mixture of hard discs: x_i = k_i f_i / sum(k f).
    parameters = np.array([[math.log(4.0), 0.25, 0.], [math.log(0.5), 0.25, 0.]])
    surface = model(1., parameters)
    f = np.array([0.4, 2.2])
    q1, q2, _ = surface(f)
    weight = np.exp(parameters[:, 0]) * f
    np.testing.assert_allclose(q1 / (q1 + q2), weight[0] / weight.sum(), rtol=1e-10)
    lumped = pure_loading(weight.sum(), 0., 0.25, 0., 1.)[0]
    assert q1 + q2 == pytest.approx(lumped, rel=1e-10)


@pytest.mark.parametrize("workflow", sorted(EXPONENT))
def test_training_recovers_parameters(workflow):
    m = EXPONENT[workflow]
    pure = [(PRESSURES, pure_loading(PRESSURES, *row, m)) for row in PARAMETERS]
    trained = train(workflow, pure)
    np.testing.assert_allclose(trained.parameters, PARAMETERS, rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model(m)([0.6, 2.])[:2], rtol=1e-6)


def test_unstable_film_and_bad_input_are_rejected():
    # A cross attraction above the critical value: the mixture path reaches a two-dimensional phase change.
    parameters = np.array([[math.log(4.0), 0.2, 0.2 * 9.], [math.log(3.0), 0.2, 0.2 * 9.]])
    with pytest.raises(ValueError, match="unstable"):
        model(1., parameters)([5., 5.])
    with pytest.raises(ValueError, match="nonnegative"):
        model(1.)([0.2, -0.1])
    with pytest.raises(ValueError, match="Four distinct"):
        train("EOS2D_vdW", [(np.array([1., 2., 3.]), np.array([.3, .5, .7]))] * 2)
    with pytest.raises(ValueError, match="does not identify"):
        train("EOS2D_vdW", [(PRESSURES, 0.01 * PRESSURES)] * 2)
    with pytest.raises(ValueError, match="Unknown"):
        train("EOS2D", [])
