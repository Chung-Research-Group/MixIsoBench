import math

import numpy as np
import pytest

from mixture_isotherms.surface_eos.nitta_mobile import (FRACTIONS, NODES, PACKING, SUBCRITICAL, MobilePatchwise,
                                                        critical_attraction, fit_pure, patch_log_affinity, pure_loading,
                                                        train)

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# Rows are (q0 mol/kg, ln K0 with K0 in 1/bar, w, u = v / kT) of two gases.
PARAMETERS = np.array([[6.0, -1.5, 3.0, 4.0], [9.0, -4.0, 1.5, 2.0]])
T0 = 298.15
# Table 2 of the paper, adsorbent KF-1500: q0 (mol/kg), v / k (K), ln A0 (A0 in 1/kPa), eps0 / k (K), gamma.
TABLE_2 = {"CH4": (20.42, 713., -13.869, 1302., 0.6392), "C2H4": (17.80, 1079., -14.254, 1827., 0.6688),
           "C2H6": (16.56, 1035., -14.522, 2104., 0.5594), "CO2": (35.48, 937., -15.393, 1779., 0.5162)}
# Table 3 of the paper, measured at 298.15 K and 500 kPa: y1, q1 and q2 (mol/kg).
TABLE_3 = {
    ("CH4", "C2H4"): [(0.387, 0.47, 5.45), (0.448, 0.55, 5.24), (0.522, 0.69, 4.88), (0.577, 0.82, 4.56),
                      (0.694, 1.09, 3.93), (0.753, 1.28, 3.55), (0.810, 1.53, 3.04), (0.875, 1.89, 2.33)],
    ("CH4", "C2H6"): [(0.111, 0.03, 6.96), (0.228, 0.14, 6.65), (0.330, 0.26, 6.34), (0.416, 0.37, 6.05),
                      (0.555, 0.64, 5.38), (0.669, 0.87, 4.77), (0.801, 1.28, 3.76), (0.868, 1.62, 3.03)],
    ("CO2", "C2H4"): [(0.345, 0.49, 5.85), (0.478, 1.23, 5.08), (0.553, 1.64, 4.65), (0.633, 1.98, 4.13),
                      (0.706, 2.55, 3.51), (0.789, 3.23, 2.77)],
    ("CO2", "C2H6"): [(0.261, 0.19, 6.64), (0.346, 0.49, 6.25), (0.483, 1.11, 5.47), (0.555, 1.48, 5.04),
                      (0.635, 1.83, 4.57), (0.732, 2.49, 3.68), (0.788, 2.81, 3.22), (0.811, 3.05, 2.98),
                      (0.857, 3.55, 2.43)],
}


def model(parameters=PARAMETERS, interaction=0.):
    capacity, log_k, width, attraction = np.asarray(parameters).T
    return MobilePatchwise(capacity, log_k[:, None] + width[:, None] * NODES[None, :], attraction, WINDOWS,
                           interaction)


def paper_model(first, second, interaction=0.):
    """The mixture model with the parameters of Table 2 at 298.15 K. ln(100) changes 1/kPa to 1/bar."""
    rows = [TABLE_2[first], TABLE_2[second]]
    return MobilePatchwise(np.array([row[0] for row in rows]),
                           np.array([patch_log_affinity(row[2] + math.log(100.), row[3] / T0, row[4]) for row in rows]),
                           np.array([row[1] / T0 for row in rows]), np.array([[0.01, 12.], [0.01, 12.]]), interaction)


def printed_log_fugacity(eta, capacity, attraction, log_k, k12=0.):
    """Eq. (19) with Eq. (36) and beta_i / beta_j = q_j0 / q_i0, written term by term."""
    total = eta.sum()
    value = np.empty(2)
    for i in range(2):
        size = sum(capacity[j] / capacity[i] * eta[j] for j in range(2))
        pull = sum(math.sqrt(attraction[i] * attraction[j] * capacity[j] / capacity[i]) * (1. - k12 * (i != j)) * eta[j]
                   for j in range(2))
        value[i] = (math.log(eta[i]) - math.log(1. - total) + total / (1. - total)
                    + size * (2. - total) / (1. - total) ** 2 - pull - log_k[i])
    return value


def test_table_1_is_the_sixteen_point_hermite_gauss_formula():
    points, weights = np.polynomial.hermite.hermgauss(16)
    np.testing.assert_allclose(points[points > 0][:4], NODES, atol=5e-5)
    np.testing.assert_allclose(2. * weights[points > 0][:4] / math.sqrt(math.pi), FRACTIONS, atol=5e-4)
    assert FRACTIONS.sum() == pytest.approx(1., abs=1e-12)


def test_critical_point_of_one_patch_is_the_printed_value():
    attraction, density = critical_attraction()
    assert attraction == pytest.approx(11.68, abs=5e-3)
    assert density == pytest.approx(0.2153, abs=5e-5)


def test_pure_isotherm_is_equation_10_on_each_patch():
    # One affinity on all patches: the surface is homogeneous and eta = 0.907 q / q0 (Eq. 31).
    capacity, log_k, attraction = 6.0, -1.5, 4.0
    fugacity = np.array([1e-4, 0.05, 2., 300.])
    eta = PACKING * pure_loading(fugacity, capacity, np.full(4, log_k), attraction) / capacity
    printed = np.log(eta) - np.log(1. - eta) + (3. - 2. * eta) * eta / (1. - eta) ** 2 - attraction * eta
    np.testing.assert_allclose(printed, log_k + np.log(fugacity), rtol=1e-11, atol=1e-11)
    # Eq. (29): the loading of a heterogeneous surface is the weighted sum over the patches.
    log_affinity = log_k + 3.0 * NODES
    parts = [pure_loading(fugacity, capacity, np.full(4, value), attraction) for value in log_affinity]
    whole = pure_loading(fugacity, capacity, log_affinity, attraction)
    np.testing.assert_allclose(whole, FRACTIONS @ parts, rtol=1e-12)
    # Henry limit: (q0 / 0.907) sum_m f(m) K(m).
    henry = capacity / PACKING * (FRACTIONS @ np.exp(log_affinity))
    assert pure_loading(1e-10, capacity, log_affinity, attraction)[0] / 1e-10 == pytest.approx(henry, rel=1e-6)


def test_equation_33_gives_the_patch_affinities():
    log_a0, energy, gamma, ratio = -13.869, 1302. / 323.15, 0.6392, 323.15 / T0
    for patch, t in enumerate(NODES):
        printed = log_a0 - .5 * math.log((1. + gamma * t) * ratio) + energy * (1. + gamma * t)
        assert patch_log_affinity(log_a0, energy, gamma, ratio)[patch] == pytest.approx(printed, rel=1e-13)


@pytest.mark.parametrize("interaction", [0., 0.6])
def test_mixture_equation_is_the_printed_equation(interaction):
    surface = model(interaction=interaction)
    capacity, attraction = PARAMETERS[:, 0], PARAMETERS[:, 3]
    for patch in range(4):
        for eta in (np.array([0.2, 0.3]), np.array([0.01, 0.6]), np.array([0.45, 0.02])):
            printed = printed_log_fugacity(eta, capacity, attraction, surface.log_affinity[:, patch], interaction)
            np.testing.assert_allclose(surface.log_fugacity(eta, patch), printed, rtol=1e-12, atol=1e-12)
    # The solved coverages satisfy the printed equation at the given fugacities.
    log_f = np.log([0.6, 2.])
    for follow in (None, True, False):
        coverage = surface.coverage(log_f, follow=follow)
        for patch in range(4):
            printed = printed_log_fugacity(coverage[patch], capacity, attraction, surface.log_affinity[:, patch],
                                           interaction)
            np.testing.assert_allclose(printed, log_f, rtol=0, atol=1e-10)
    q1, q2, _ = surface(np.exp(log_f))
    np.testing.assert_allclose((q1, q2), capacity / PACKING * (FRACTIONS @ surface.coverage(log_f)), rtol=1e-12)


def test_parameters_of_table_2_agree_with_the_binary_data_of_table_3():
    # The paper tabulates measured loadings, not calculated ones. It reports that k12 = 0 describes the two
    # methane pairs and that the carbon dioxide pairs need k12 = 0.65 and 0.60 (Figs. 3 to 6).
    # The fugacity coefficients at 500 kPa are set to one here.
    def deviation(pair, interaction):
        surface = paper_model(*pair, interaction)
        return np.array([np.subtract(surface([5. * y, 5. * (1. - y)])[:2], (q1, q2)) for y, q1, q2 in TABLE_3[pair]])

    for pair in (("CH4", "C2H4"), ("CH4", "C2H6")):
        assert np.abs(deviation(pair, 0.)).max() < 0.3
    for pair, interaction in ((("CO2", "C2H4"), 0.65), (("CO2", "C2H6"), 0.60)):
        predicted = np.abs(deviation(pair, 0.)).mean(axis=0)
        fitted = np.abs(deviation(pair, interaction)).mean(axis=0)
        assert predicted[0] > 0.6 and fitted[0] < 0.25
        assert fitted.max() < 0.35
    # Pure-component loadings at 500 kPa, the ends of the curves of Fig. 3 (about 3.0 and 6.8 mol/kg).
    surface = paper_model("CH4", "C2H4")
    assert surface([5., 0.])[0] == pytest.approx(3.016, abs=2e-3)
    assert surface([0., 5.])[1] == pytest.approx(6.824, abs=2e-3)


def test_limits():
    surface = model()
    capacity, log_k, width, attraction = PARAMETERS.T
    assert surface([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = surface(f)
        alone = pure_loading(0.8, capacity[i], log_k[i] + width[i] * NODES, attraction[i])[0]
        assert out[i] == pytest.approx(alone, rel=1e-12)
        assert out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert surface(f)[i] == pytest.approx(alone, rel=1e-9)
    # Henry limit of the mixture: each loading is its own Henry coefficient times its fugacity.
    henry = capacity / PACKING * (np.exp(log_k[:, None] + width[:, None] * NODES[None, :]) @ FRACTIONS)
    f = np.array([3e-9, 2e-8])
    np.testing.assert_allclose(surface(f)[:2], henry * f, rtol=1e-5)
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = model(np.array([PARAMETERS[0], PARAMETERS[0]]))
    alone = pure_loading(1.2, capacity[0], log_k[0] + width[0] * NODES, attraction[0])[0]
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * alone, rtol=1e-10)
    # Component order.
    swapped = model(PARAMETERS[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], surface([0.6, 2.])[:2], rtol=1e-10)
    assert surface([30., 1.])[2] and surface([1., 1e-4])[2] and not surface([3., 1.])[2]


def test_no_attraction_equal_area_and_equal_width_reduce_to_one_pure_isotherm():
    # Then eta_i / eta = K_i f_i / sum_j K_j f_j on each patch and the total is the pure-component isotherm of the sum.
    parameters = np.array([[6.0, -1.5, 2.5, 0.], [6.0, -3.0, 2.5, 0.]])
    surface = model(parameters)
    f = np.array([0.4, 2.2])
    weight = np.exp(parameters[:, 1]) * f
    q1, q2, _ = surface(f)
    assert q1 / (q1 + q2) == pytest.approx(weight[0] / weight.sum(), rel=1e-10)
    assert q1 + q2 == pytest.approx(pure_loading(weight.sum(), 6.0, 2.5 * NODES, 0.)[0], rel=1e-10)


@pytest.mark.parametrize("interaction", [0., 0.6])
def test_gibbs_adsorption_reciprocity_of_the_solved_loadings(interaction):
    surface = model(interaction=interaction)
    f = np.array([1.2, 3.5])
    step = 1e-5
    d12 = (surface([f[0], f[1] * math.exp(step)])[0] - surface([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (surface([f[0] * math.exp(step), f[1]])[1] - surface([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0


def test_path_from_the_henry_limit_and_the_limit_of_stability():
    # A pair of discs of similar area: the direct solution and the path agree and the range of stability is wide.
    surface = model()
    assert surface.convex_below > 0.95
    np.testing.assert_allclose(surface.coverage(np.log([0.6, 2.]), follow=True),
                               surface.coverage(np.log([0.6, 2.]), follow=False), rtol=1e-9)
    # Discs of very different area with strong attraction. The direct iteration ends on a root that is not
    # stable. The default follows the low-density branch, which exists at this state.
    uneven = MobilePatchwise(np.array([2., 25.]), np.array([-6., -4.])[:, None] + np.array([4., 3.])[:, None] * NODES,
                             np.array([10., 11.]), WINDOWS)
    assert uneven.convex_below < 0.5
    log_f = np.array([5., -4.])
    with pytest.raises(ValueError, match="unstable"):
        uneven.coverage(log_f, follow=False)
    np.testing.assert_allclose(uneven.coverage(log_f), uneven.coverage(log_f, follow=True), rtol=1e-12)
    assert np.isfinite(uneven(np.exp(log_f))[:2]).all()
    # A state behind the limit of local stability of the low-density branch is rejected.
    demixing = MobilePatchwise(np.array([5., 16.]), np.array([-4., -1.])[:, None] + np.array([6., 7.])[:, None] * NODES,
                               np.array([1., 7.]), WINDOWS)
    with pytest.raises(ValueError, match="unstable"):
        demixing(np.exp([7., -4.]))
    assert np.isfinite(demixing([1e-3, 1e-5])[:2]).all()


def test_training_recovers_parameters():
    pure = [(PRESSURES, pure_loading(PRESSURES, row[0], row[1] + row[2] * NODES, row[3])) for row in PARAMETERS]
    for row, (f, q) in zip(PARAMETERS, pure):
        np.testing.assert_allclose(fit_pure(f, q), row, rtol=1e-6)
        # The attraction can be fixed, as the paper does with the Lennard-Jones depth.
        np.testing.assert_allclose(fit_pure(f, q, attraction=row[3]), row, rtol=1e-6)
    trained = train("Nitta_mobile", pure)
    np.testing.assert_allclose(trained.capacity, PARAMETERS[:, 0], rtol=1e-6)
    np.testing.assert_allclose(trained.attraction, PARAMETERS[:, 3], rtol=1e-6)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model()([0.6, 2.])[:2], rtol=1e-6)
    assert trained([0.6, 2.])[2] is False and trained([0.6, 25.])[2] is True
    # Data in the other order give the same model with the gases exchanged.
    np.testing.assert_allclose(train("Nitta_mobile", pure[::-1])([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2],
                               rtol=1e-6)


def test_fit_of_an_isotherm_of_another_form_stays_in_the_bounds():
    langmuir = 3.0 * 2.0 * PRESSURES / (1. + 2.0 * PRESSURES)
    capacity, log_k, width, attraction = fit_pure(PRESSURES, langmuir)
    assert capacity > PACKING * langmuir.max() and 0. <= width <= 12.
    assert 0. <= attraction <= SUBCRITICAL * critical_attraction()[0]
    fitted = pure_loading(PRESSURES, capacity, log_k + width * NODES, attraction)
    assert np.abs(fitted - langmuir).max() < 0.1


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, -0.1])
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, math.inf])
    with pytest.raises(ValueError, match="Four distinct"):
        train("Nitta_mobile", [(np.array([1., 2., 3.]), np.array([.3, .5, .7]))] * 2)
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        fit_pure(np.array([0., 1., 2., 3., 4.]), np.array([.1, .3, .5, .6, .7]))
    with pytest.raises(ValueError, match="does not identify"):
        train("Nitta_mobile", [(PRESSURES, 0.01 * PRESSURES)] * 2)
    with pytest.raises(ValueError, match="below the critical value"):
        fit_pure(PRESSURES, 0.01 * PRESSURES, attraction=12.)
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("Nitta_mobile", [(PRESSURES, 0.01 * PRESSURES)])
    with pytest.raises(ValueError, match="Unknown"):
        train("Nitta", [])
    with pytest.raises(ValueError, match="11.68"):
        model(np.array([[6.0, -1.5, 3.0, 12.0], [9.0, -4.0, 1.5, 2.0]]))
    with pytest.raises(ValueError, match="four patches"):
        MobilePatchwise(np.array([1., 2.]), np.zeros((2, 3)), np.zeros(2), WINDOWS)
    with pytest.raises(ValueError, match="sum below one"):
        model().log_fugacity(np.array([0.6, 0.5]), 0)
