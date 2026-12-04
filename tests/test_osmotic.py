import math

import numpy as np
import pytest

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.lattice.osmotic import OsmoticSolution, fit_pure, pure_loading, train

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# Rows are (K in bar, a_m in mol/kg, g).
PARAMETERS = np.array([[0.3, 4.0, 1.4], [2.0, 2.5, 0.8]])
LOADINGS = (np.array([0.7, 1.3]), np.array([0.05, 2.2]), np.array([3.4, 0.2]), np.array([1e-4, 2e-5]))


def model(parameters=PARAMETERS):
    return OsmoticSolution(np.asarray(parameters, dtype=float), WINDOWS)


def paper_log_fugacity(loading, parameters):
    """Part II, eq 14 with eqs 4 and 5, written term by term in the loadings a1 and a2."""
    (k1, m1, g1), (k2, m2, g2) = parameters
    a1, a2 = loading
    total = a1 + a2
    z1, z2 = a1 / total, a2 / total
    theta1, theta2 = a1 / m1, a2 / m2
    theta12 = theta1 + theta2
    g12 = g1 * z1 + g2 * z2                                                 # eq 5
    dg_da1 = (g1 - g2) * a2 / total ** 2
    dg_da2 = (g2 - g1) * a1 / total ** 2
    bracket = math.log(1. - theta12) / theta12 + 1.
    q1 = ((theta2 * g12 * (m1 - m2) / (m1 * theta12) + total * dg_da1) * bracket
          + a2 * dg_da1 * math.log(m1 * g1 / (m2 * g2)))
    q2 = ((theta1 * g12 * (m2 - m1) / (m2 * theta12) + total * dg_da2) * bracket
          + a1 * dg_da2 * math.log(m2 * g2 / (m1 * g1)))
    p1 = k1 * z1 * (g12 * total / (m1 * g1 * (1. - theta12))) ** (g12 + total * dg_da1) * math.exp(q1)
    p2 = k2 * z2 * (g12 * total / (m2 * g2 * (1. - theta12))) ** (g12 + total * dg_da2) * math.exp(q2)
    return np.log([p1, p2])


def test_equilibrium_equation_is_the_printed_equation():
    osmotic = model()
    for loading in LOADINGS:
        np.testing.assert_allclose(osmotic.log_fugacity(loading), paper_log_fugacity(loading, PARAMETERS),
                                   rtol=1e-11, atol=1e-11)


def test_gibbs_adsorption_equation_with_the_printed_potential():
    # a1 d(ln f1) + a2 d(ln f2) = d(Phi / R T) with Phi of part II, eq 7, and the symmetry that follows from it.
    osmotic = model()
    for loading in LOADINGS[:3]:
        slope, potential = np.empty((2, 2)), np.empty(2)
        for j in range(2):
            step = np.zeros(2)
            step[j] = 1e-6
            slope[:, j] = (osmotic.log_fugacity(loading + step) - osmotic.log_fugacity(loading - step)) / 2e-6
            potential[j] = (osmotic.potential(loading + step) - osmotic.potential(loading - step)) / 2e-6
        np.testing.assert_allclose(loading @ slope, potential, rtol=1e-7)
        assert slope[0, 1] == pytest.approx(slope[1, 0], rel=1e-7)
        assert osmotic.stable(loading)
        np.testing.assert_allclose(osmotic(np.exp(osmotic.log_fugacity(loading)))[:2], loading, rtol=1e-10)


def test_reciprocity_and_potential_of_the_solved_loadings():
    osmotic = model()
    f = np.array([1.2, 3.5])
    step = 1e-5
    up, down = osmotic([f[0], f[1] * math.exp(step)]), osmotic([f[0], f[1] * math.exp(-step)])
    right, left = osmotic([f[0] * math.exp(step), f[1]]), osmotic([f[0] * math.exp(-step), f[1]])
    d12 = (up[0] - down[0]) / (2 * step)
    d21 = (right[1] - left[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0
    # d(Phi / R T) / d(ln f1) = q1.
    q1 = osmotic(f)[0]
    assert (osmotic.potential(right[:2]) - osmotic.potential(left[:2])) / (2 * step) == pytest.approx(q1, rel=1e-6)


def test_pure_isotherm_and_pure_limit():
    osmotic = model()
    assert osmotic([0., 0.]) == (0., 0., False)
    for i, (half, capacity, g) in enumerate(PARAMETERS):
        loading = pure_loading(0.8, half, capacity, g)
        assert half * (loading / (capacity - loading)) ** g == pytest.approx(0.8, rel=1e-12)      # part I, eq 17
        f = np.zeros(2)
        f[i] = 0.8
        out = osmotic(f)
        assert out[i] == pytest.approx(loading, rel=1e-12) and out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert osmotic(f)[i] == pytest.approx(loading, rel=1e-9)
    assert pure_loading(0., 0.3, 4., 1.4) == 0.
    assert osmotic([30., 1.])[2] and not osmotic([3., 1.])[2]


def test_langmuir_limit_of_equal_capacities():
    # Part II, condition 3: g = 1 and a_m1 = a_m2 give p_i = a_i / [b_i (a_m - a1 - a2)].
    parameters = np.array([[0.5, 3.0, 1.], [2.0, 3.0, 1.]])
    f = np.array([0.6, 1.9])
    affinity = 1. / parameters[:, 0]
    np.testing.assert_allclose(model(parameters)(f)[:2], 3. * affinity * f / (1. + affinity @ f), rtol=1e-10)


def test_equal_products_give_an_ideal_adsorbed_solution():
    # Part II, eqs 8 to 10: a_m1 g1 = a_m2 g2 gives Raoult's law at constant Phi, which is IAST of the pure-component isotherms.
    parameters = np.array([[0.3, 4.0, 0.75], [2.0, 2.5, 1.2]])
    osmotic = model(parameters)
    ideal = IASTModel([PureIsotherm("S", (capacity, 1. / half, 1. / g)) for half, capacity, g in parameters])
    for f in ([0.6, 1.9], [0.01, 7.], [12., 0.3]):
        loading = np.array(osmotic(f)[:2])
        np.testing.assert_allclose(loading, ideal.state(np.array(f))["n"], rtol=1e-8)
        # Eq 9: p_i = K_i z_i [theta / (1 - theta)]**g_i.
        theta = loading @ (1. / parameters[:, 1])
        printed = parameters[:, 0] * loading / loading.sum() * (theta / (1. - theta)) ** parameters[:, 2]
        np.testing.assert_allclose(printed, f, rtol=1e-9)
    # With other products the model is not the ideal adsorbed solution.
    ideal = IASTModel([PureIsotherm("S", (capacity, 1. / half, 1. / g)) for half, capacity, g in PARAMETERS])
    assert abs(model()([1., 1.])[1] / ideal.state(np.array([1., 1.]))["n"][1] - 1.) > 0.1


def test_unit_osmotic_coefficients_and_unequal_capacities():
    # Part I, eqs 36 to 38: g1 = g2 = g12 = 1 and a_m1 different from a_m2.
    parameters = np.array([[0.5, 4.0, 1.], [2.0, 2.0, 1.]])
    (k1, m1, _), (_, m2, _) = parameters
    osmotic = model(parameters)
    loading = np.array([1.1, 0.6])
    z1, z2 = loading / loading.sum()
    limit = 1. / (z1 / m1 + z2 / m2)
    theta = loading.sum() / limit
    printed = (math.log(k1 * z1) + math.log(theta / (1. - theta))
               + z2 * limit * (1. / m2 - 1. / m1) * (math.log(1. - theta) / theta + 1.) + math.log(limit / m1))
    assert osmotic.log_fugacity(loading)[0] == pytest.approx(printed, rel=1e-12)
    # Part II, condition 2: at small filling the Henry coefficient of a gas in the mixture is that of the pure gas.
    for z2 in (0.2, 0.9):
        dilute = 1e-9 * np.array([1. - z2, z2])
        np.testing.assert_allclose(np.exp(osmotic.log_fugacity(dilute)) / dilute,
                                   parameters[:, 0] / parameters[:, 1], rtol=1e-6)
    f = np.array([1e-7, 3e-7])
    np.testing.assert_allclose(osmotic(f)[:2], parameters[:, 1] * f / parameters[:, 0], rtol=1e-5)


def test_activity_coefficients_at_zero_loading():
    # Limit of part II, eq 15 at theta -> 0: ln gamma_1 = A z2**2 with A = (g1 - g2) ln[a_m1 g1 / (a_m2 g2)].
    osmotic = model()
    (k1, m1, g1), (_, m2, g2) = PARAMETERS
    margules = (g1 - g2) * math.log(m1 * g1 / (m2 * g2))
    for z2 in (0.2, 0.5, 0.8):
        loading = 1e-7 * np.array([1. - z2, z2])
        filling = -math.expm1(-osmotic.potential(loading) / (m1 * g1))           # pure gas 1 at the same Phi
        pure = math.log(k1) + g1 * math.log(filling / (1. - filling))
        activity = osmotic.log_fugacity(loading)[0] - pure - math.log(1. - z2)
        assert activity == pytest.approx(margules * z2 * z2, rel=1e-5)


def test_identical_gases_and_component_order():
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = model([PARAMETERS[0], PARAMETERS[0]])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * pure_loading(1.2, *PARAMETERS[0]),
                               rtol=1e-10)
    swapped = model(PARAMETERS[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model()([0.6, 2.])[:2], rtol=1e-10)


def test_training_recovers_parameters():
    pure = [(PRESSURES, pure_loading(PRESSURES, *row)) for row in PARAMETERS]
    trained = train("Osmotic_BSY", pure)
    np.testing.assert_allclose(trained.parameters, PARAMETERS, rtol=1e-6)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model()([0.6, 2.])[:2], rtol=1e-6)
    # A Langmuir isotherm is the osmotic isotherm with g = 1.
    np.testing.assert_allclose(fit_pure(PRESSURES, 3. * 2. * PRESSURES / (1. + 2. * PRESSURES)), (0.5, 3., 1.),
                               rtol=1e-6)


def test_unstable_adsorbed_phase_is_rejected():
    # Very different osmotic coefficients: the equations have three solutions in a range of fugacities.
    osmotic = model([[1., 1., 1.], [1., 1., 5.]])
    loading = np.array([0.45, 0.4])
    assert not osmotic.stable(loading)
    with pytest.raises(ValueError, match="unstable"):
        osmotic(np.exp(osmotic.log_fugacity(loading)))
    # The same parameters have one stable solution at other fugacities.
    single = np.array(osmotic([0.2, 2.])[:2])
    assert osmotic.stable(single)
    np.testing.assert_allclose(np.exp(osmotic.log_fugacity(single)), [0.2, 2.], rtol=1e-9)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, -0.1])
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, math.inf])
    with pytest.raises(ValueError, match="limiting adsorption"):
        model().log_fugacity(np.array([3.9, 1.0]))
    with pytest.raises(ValueError, match="K > 0"):
        model([[0.3, 4.0, 0.], [2.0, 2.5, 0.8]])
    with pytest.raises(ValueError, match="Four distinct"):
        train("Osmotic_BSY", [(np.array([1., 2., 3.]), np.array([.3, .5, .7]))] * 2)
    with pytest.raises(ValueError, match="does not identify"):
        train("Osmotic_BSY", [(PRESSURES, 0.01 * PRESSURES)] * 2)
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        fit_pure(np.array([0., 1., 2., 3., 4.]), np.array([.1, .3, .5, .6, .7]))
    with pytest.raises(ValueError, match="Two pure"):
        train("Osmotic_BSY", [(PRESSURES, 0.5 * PRESSURES / (1. + PRESSURES))])
    with pytest.raises(ValueError, match="Unknown"):
        train("Osmotic", [])
