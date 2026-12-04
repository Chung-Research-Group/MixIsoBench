import math

import numpy as np
import pytest
from scipy.optimize import brentq

from mixture_isotherms.lattice.ruthven_wong import RuthvenWong, fit_pure_pair, train

PRESSURES = np.geomspace(1e-3, 20., 25)
# Density (mol/kg), K (per bar) and R_2, R_3 of two gases.
DENSITY = 1.2
HENRY = np.array([5., 0.4])
INTERACTION = np.array([[0.5, 0.1], [0.8, 0.3]])
# Table I of Ruthven and Wong (1985), 409 K, 13X: K in molecules per cage per Torr and the two coefficients
# that the table names R_1 and R_2 (two and three molecules in a cage). A is cyclohexane and B is n-heptane.
TABLE_K = np.array([1.33, 7.0])
TABLE_R = np.array([[0.296, 0.038], [0.665, 0.005]])


def model(henry=HENRY, interaction=INTERACTION, density=DENSITY):
    return RuthvenWong.from_parameters(density, henry, interaction, [[1e-3, 20.], [1e-3, 20.]])


def paper_binary(f, henry, coefficients):
    """Eqs 1, 3 and 6 of the paper, term by term. coefficients[g][s] is R_s of gas g, with R_1 = 1."""
    m = len(coefficients[0])
    partition, first, second = 0., 0., 0.
    for i in range(m + 1):
        for j in range(m + 1 - i):
            s = i + j
            term = 1.
            if s:
                mean = (coefficients[0][s - 1] ** i * coefficients[1][s - 1] ** j) ** (1. / s)
                term = ((henry[0] * f[0]) ** i * (henry[1] * f[1]) ** j / (math.factorial(i) * math.factorial(j))
                        * mean)
            partition += term
            first += i * term
            second += j * term
    return first / partition, second / partition


def test_pure_isotherm_is_eq_5():
    paper = RuthvenWong.from_parameters(1., TABLE_K, TABLE_R)
    for gas in range(2):
        r2, r3 = TABLE_R[gas]
        for pressure in (0.05, 2., 20., 100.):
            u = TABLE_K[gas] * pressure
            printed = (u + u ** 2 * r2 + u ** 3 * r3 / 2.) / (1. + u + u ** 2 * r2 / 2. + u ** 3 * r3 / 6.)
            assert paper.pure_loading(gas, pressure)[0] == pytest.approx(printed, rel=1e-12)
            f = np.zeros(2)
            f[gas] = pressure
            assert paper(f)[gas] == pytest.approx(printed, rel=1e-12)
    # The loading goes to m molecules in each subsystem.
    assert paper.pure_loading(0, 1e9)[0] == pytest.approx(3., rel=1e-6)


def test_binary_is_eqs_3_and_6():
    for interaction in (INTERACTION, np.array([[0.5, 0.1], [0.8, 0.]]), np.array([[2.5, 0.], [0., 0.]])):
        surface = model(interaction=interaction)
        coefficients = np.column_stack([np.ones(2), interaction])
        for f in ([0.6, 2.], [0.01, 15.], [8., 0.3]):
            c = paper_binary(f, HENRY, coefficients)
            np.testing.assert_allclose(surface(f)[:2], DENSITY * np.array(c), rtol=1e-12)
    # A larger subsystem (m = 6, the size of the one-cage fit of Table II of the paper) with other coefficients.
    six = np.array([[0.99, 1.167, 0.537, 0.147, 0.018], [0.967, 1.1, 0.9, 0.636, 0.]])
    surface = RuthvenWong.from_parameters(1., [0.16, 0.018], six)
    assert surface.max_occupancy == 6
    c = paper_binary([40., 300.], [0.16, 0.018], np.column_stack([np.ones(2), six]))
    np.testing.assert_allclose(surface([40., 300.])[:2], c, rtol=1e-12)


def test_two_molecule_subsystem_is_the_ideal_model_of_rota():
    # Rota et al. (1988), eq 2 with R_12 = sqrt(R_11 R_22) (eq 3 with delta = 0), and eq 4 for two gases.
    r11, r22 = 0.2052, 5.1328e-3
    r12 = math.sqrt(r11 * r22)
    surface = RuthvenWong.from_parameters(1., [13.779, 444.82], [[r11], [r22]])
    for pressure in ([0.02, 0.001], [0.5, 0.4], [0.05, 0.9]):
        a1, a2 = 13.779 * pressure[0], 444.82 * pressure[1]
        denominator = 1. + a1 + a2 + a1 ** 2 * r11 / 2. + a2 ** 2 * r22 / 2. + a1 * a2 * r12
        n1 = (a1 + a1 ** 2 * r11 + a1 * a2 * r12) / denominator
        n2 = (a2 + a2 ** 2 * r22 + a1 * a2 * r12) / denominator
        np.testing.assert_allclose(surface(pressure)[:2], (n1, n2), rtol=1e-12)
        general = 1. + a1 * (1. + .5 * (a1 * r11 + a2 * r12)) + a2 * (1. + .5 * (a1 * r12 + a2 * r22))
        assert surface(pressure)[0] == pytest.approx(a1 * (1. + a1 * r11 + a2 * r12) / general, rel=1e-12)


def test_crossing_of_the_curves_of_figure_4():
    # Figure 4 of the paper (409 K): the curves of the two gases cross near Y_A = 0.77 and 1.35 molecules per
    # cage at 100 Torr, near 0.79 and 1.25 at 50 Torr and near 0.82 and 1.10 at 15 Torr (read from the graph).
    paper = RuthvenWong.from_parameters(1., TABLE_K, TABLE_R)

    def crossing(pressure):
        y = brentq(lambda v: np.subtract(*paper([v * pressure, (1. - v) * pressure])[:2]), 1e-6, 1. - 1e-6)
        return y, paper([y * pressure, (1. - y) * pressure])[0]

    for pressure, fraction, loading in ((100., 0.77, 1.35), (50., 0.79, 1.25), (15., 0.82, 1.10)):
        y, c = crossing(pressure)
        assert y == pytest.approx(fraction, abs=0.03)
        assert c == pytest.approx(loading, abs=0.08)
    np.testing.assert_allclose(crossing(100.), (0.77215, 1.34343), atol=1e-5)


def test_limits():
    surface = model()
    assert surface([0., 0.]) == (0., 0., False)
    for gas in range(2):
        f = np.zeros(2)
        f[gas] = 0.8
        out = surface(f)
        assert out[gas] == pytest.approx(surface.pure_loading(gas, 0.8)[0], rel=1e-12)
        assert out[1 - gas] == 0.
        f[1 - gas] = 1e-13
        assert surface(f)[gas] == pytest.approx(out[gas], rel=1e-9)
    # Henry limit of the mixture: q_i = density K_i f_i.
    np.testing.assert_allclose(surface([2e-9, 5e-9])[:2], DENSITY * HENRY * np.array([2e-9, 5e-9]), rtol=1e-6)
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = model(HENRY[[0, 0]], INTERACTION[[0, 0]])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * surface.pure_loading(0, 1.2)[0],
                               rtol=1e-12)
    # Component order.
    swapped = model(HENRY[::-1], INTERACTION[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], surface([0.6, 2.])[:2], rtol=1e-12)
    assert surface([30., 1.])[2] and surface([3., 1e-4])[2] and not surface([3., 1.])[2]


def test_loadings_are_derivatives_of_one_partition_function():
    surface = model()
    f = np.array([1.2, 3.5])
    step = 1e-5
    up, down = math.exp(step), math.exp(-step)
    d12 = (surface([f[0], f[1] * up])[0] - surface([f[0], f[1] * down])[0]) / (2 * step)
    d21 = (surface([f[0] * up, f[1]])[1] - surface([f[0] * down, f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-7)
    assert d12 < 0
    slope = (surface.log_partition([f[0] * up, f[1]]) - surface.log_partition([f[0] * down, f[1]])) / (2 * step)
    assert DENSITY * slope == pytest.approx(surface(f)[0], rel=1e-8)


@pytest.mark.parametrize("m", [1, 2, 3, 4])
def test_ideal_lattice_coefficients_give_the_extended_langmuir_equation(m):
    # Xi = (1 + b_A f_A + b_B f_B)**m: K = m b and R_s = m! / ((m - s)! m**s) for both gases.
    affinity = np.array([2., 0.3])
    lattice = [math.factorial(m) / (math.factorial(m - s) * m ** s) for s in range(2, m + 1)]
    surface = RuthvenWong.from_parameters(0.9, m * affinity, np.array([lattice, lattice]).reshape(2, m - 1))
    f = np.array([0.7, 4.])
    np.testing.assert_allclose(surface(f)[:2], 0.9 * m * affinity * f / (1. + affinity @ f), rtol=1e-12)


def test_training_recovers_parameters():
    truth = model()
    pure = [(PRESSURES, truth.pure_loading(gas, PRESSURES)) for gas in range(2)]
    trained = train("Ruthven_generalized", pure)
    assert trained.density == pytest.approx(DENSITY, rel=1e-6)
    np.testing.assert_allclose(trained.henry, HENRY, rtol=1e-6)
    np.testing.assert_allclose(trained.interaction[:, 1:], INTERACTION, rtol=1e-5)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], truth([0.6, 2.])[:2], rtol=1e-7)
    np.testing.assert_allclose(trained.windows, [[1e-3, 20.], [1e-3, 20.]])
    # The paper's way: the density of the cages is known and each gas is fitted alone.
    known = train("Ruthven_generalized", pure, model_inputs={"subsystem_density_mol_kg": DENSITY})
    np.testing.assert_allclose(known.interaction[:, 1:], INTERACTION, rtol=1e-5)
    np.testing.assert_allclose(known([0.6, 2.])[:2], truth([0.6, 2.])[:2], rtol=1e-7)
    np.testing.assert_allclose(train("Ruthven_generalized", pure[::-1])([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2],
                               rtol=1e-6)


def test_training_with_two_molecules_in_a_subsystem():
    truth = RuthvenWong.from_parameters(2., [3., 0.2], [[0.4], [0.7]])
    pure = [(PRESSURES, truth.pure_loading(gas, PRESSURES)) for gas in range(2)]
    trained = train("Ruthven_generalized", pure, model_inputs={"max_occupancy": 2})
    assert trained.max_occupancy == 2
    assert trained.density == pytest.approx(2., rel=1e-6)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], truth([0.6, 2.])[:2], rtol=1e-7)


def test_langmuir_data_with_one_capacity_give_the_extended_langmuir_equation():
    capacity, affinity = 3., np.array([2., 0.2])
    pure = [(PRESSURES, capacity * b * PRESSURES / (1. + b * PRESSURES)) for b in affinity]
    trained = train("Ruthven_generalized", pure)
    for f in (np.array([1., 1.]), np.array([0.2, 5.])):
        np.testing.assert_allclose(trained(f)[:2], capacity * affinity * f / (1. + affinity @ f), rtol=1e-6)


def test_bad_input_is_rejected():
    surface = model()
    with pytest.raises(ValueError, match="nonnegative"):
        surface([0.2, -0.1])
    with pytest.raises(ValueError, match="nonnegative"):
        surface([0.2, np.nan])
    with pytest.raises(ValueError, match="Unknown"):
        train("Ruthven", [])
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("Ruthven_generalized", [(PRESSURES, PRESSURES)])
    with pytest.raises(ValueError, match="Four distinct"):
        train("Ruthven_generalized", [(np.array([1., 2., 3.]), np.array([.3, .5, .7]))] * 2)
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        train("Ruthven_generalized", [(np.array([0., 1., 2., 3., 4.]), np.array([.1, .3, .5, .6, .7]))] * 2)
    with pytest.raises(ValueError, match="do not identify"):
        train("Ruthven_generalized", [(PRESSURES, 0.01 * PRESSURES)] * 2)
    good = [(PRESSURES, surface.pure_loading(gas, PRESSURES)) for gas in range(2)]
    with pytest.raises(ValueError, match="max_occupancy"):
        train("Ruthven_generalized", good, model_inputs={"max_occupancy": 9})
    with pytest.raises(ValueError, match="max_occupancy"):
        fit_pure_pair(good, 2.5)
    with pytest.raises(ValueError, match="may contain only"):
        train("Ruthven_generalized", good, model_inputs={"cage_density": 1.})
    with pytest.raises(ValueError, match="above the saturation"):
        train("Ruthven_generalized", good, model_inputs={"subsystem_density_mol_kg": 0.5})
    with pytest.raises(ValueError, match="positive, finite"):
        train("Ruthven_generalized", good, model_inputs={"subsystem_density_mol_kg": -1.})
    with pytest.raises(ValueError, match="nonnegative"):
        RuthvenWong.from_parameters(1., [1., 1.], [[-0.1], [0.2]])
