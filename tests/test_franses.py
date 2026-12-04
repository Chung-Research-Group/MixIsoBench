import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.adsorbed_solution.franses import (IDS, ModifiedLangmuir, ModifiedLangmuirIAS,
                                                         ScaledParticleMixture, fit_pure, train)

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# (K in 1/bar, q_m in mol/kg). Gas 2 has the smaller capacity: it is the larger molecule.
GASES = (ModifiedLangmuir(math.log(2.0), 3.0), ModifiedLangmuir(math.log(0.3), 1.2))
MODELS = (ScaledParticleMixture, ModifiedLangmuirIAS)


def model(kind, gases=GASES):
    return kind(gases, WINDOWS)


def paper_spt_log_activity(theta_1, theta_2, capacity_1, capacity_2):
    """ln(K_1 c_1) and ln(K_2 c_2) of eqs 13 to 16 of Franses et al. (1995), written term by term."""
    ratio = math.sqrt(capacity_1 / capacity_2)                                # eqs 12 and 17: R = sigma_2 / sigma_1
    free = 1. - theta_1 - theta_2
    a = ((3. * theta_1 + (1. / ratio) * (1. / ratio + 2.) * theta_2) / free
         + (theta_1 + theta_2 / ratio) ** 2 / free ** 2)                      # eq 15
    b = ((3. * theta_2 + ratio * (ratio + 2.) * theta_1) / free
         + (theta_2 + ratio * theta_1) ** 2 / free ** 2)                      # eq 16
    return np.array([math.log(theta_1) + a - math.log(free), math.log(theta_2) + b - math.log(free)])


def test_pure_isotherm_is_equations_40_and_41():
    gas = GASES[0]
    fugacity = np.array([1e-6, 0.05, 1., 30., 1e4])
    theta = gas.loading(fugacity) / gas.capacity
    printed = theta / (1. - theta) * np.exp(3. * theta / (1. - theta) + theta ** 2 / (1. - theta) ** 2)   # eq 40
    np.testing.assert_allclose(printed, math.exp(gas.log_affinity) * fugacity, rtol=1e-11)
    for f, coverage in zip(fugacity, theta):
        q, slope, potential = gas.evaluate_log(math.log(f))
        assert q == pytest.approx(gas.capacity * coverage, rel=1e-13)
        assert potential == pytest.approx(gas.capacity * coverage / (1. - coverage) ** 2, rel=1e-11)       # eq 41
        assert gas.spreading_pressure(f) == potential
        step = 1e-5
        numeric = (gas.loading(f * math.exp(step)) - gas.loading(f * math.exp(-step))) / (2. * step)
        assert slope == pytest.approx(numeric, rel=1e-7)
    # Gibbs adsorption equation: Pi / (R T) is the integral of the loading over ln f.
    integral = quad(lambda u: gas.loading(math.exp(u)), -40., math.log(30.), limit=200, epsabs=1e-12, epsrel=1e-12)[0]
    assert gas.spreading_pressure(30.) == pytest.approx(integral, rel=1e-9)
    # Henry limit, zero fugacity and saturation.
    assert gas.loading(1e-9) / 1e-9 == pytest.approx(gas.capacity * math.exp(gas.log_affinity), rel=1e-7)
    assert gas.loading(0.) == 0. and gas.evaluate_log(-math.inf) == (0., 0., 0.)
    assert gas.capacity * 0.85 < gas.loading(1e30) < gas.capacity


def test_scaled_particle_isotherm_is_the_printed_equation():
    surface = model(ScaledParticleMixture)
    log_k = np.array([g.log_affinity for g in GASES])
    for theta in ((0.3, 0.25), (0.02, 0.9), (0.6, 1e-5), (1e-8, 1e-9)):
        loading = np.array(theta) * [g.capacity for g in GASES]
        printed = paper_spt_log_activity(*theta, GASES[0].capacity, GASES[1].capacity) - log_k
        np.testing.assert_allclose(surface.log_fugacity(loading)[0], printed, rtol=1e-12, atol=1e-12)
    # One gas: eqs 13 and 15 reduce to the pure-component isotherm, eq 40.
    q = GASES[0].loading(0.7)
    assert surface.log_fugacity(np.array([q, 1e-300]))[0][0] == pytest.approx(math.log(0.7), abs=1e-12)


def test_scaled_particle_derivatives_and_symmetry():
    # The symmetry is the consistency criterion of the paper (eq 5). It needs eq 17 for the capacities.
    surface = model(ScaledParticleMixture)
    loading = np.array([0.7, 0.4])
    value, slope = surface.log_fugacity(loading)
    numeric = np.empty((2, 2))
    for j in range(2):
        step = np.zeros(2)
        step[j] = 1e-6
        numeric[:, j] = (surface.log_fugacity(loading + step)[0] - surface.log_fugacity(loading - step)[0]) / 2e-6
    np.testing.assert_allclose(slope, numeric, rtol=1e-7)
    np.testing.assert_allclose(slope, slope.T, rtol=1e-12)
    assert np.linalg.eigvalsh(slope).min() > 0
    np.testing.assert_allclose(surface(np.exp(value))[:2], loading, rtol=1e-11)


def test_ideal_adsorbed_solution_is_the_printed_equations_and_equal_to_iast():
    solution = model(ModifiedLangmuirIAS)
    capacity = np.array([g.capacity for g in GASES])
    affinity = np.exp([g.log_affinity for g in GASES])
    reference = IASTModel(list(GASES))
    for f in (np.array([0.5, 2.]), np.array([1e-4, 3.]), np.array([200., 0.01]), np.array([1e3, 1e4])):
        state = solution.state(f)
        t, x, f0 = state["t"], state["x"], state["reference_fugacity"]
        np.testing.assert_allclose(affinity * f0, t * np.exp(3. * t + t * t), rtol=1e-10)                 # eq 43
        assert capacity[0] * t[0] * (1. + t[0]) == pytest.approx(capacity[1] * t[1] * (1. + t[1]), rel=1e-12)  # eq 44
        ratio = capacity[0] / capacity[1]
        assert t[1] == pytest.approx(.5 * (math.sqrt(1. + 4. * ratio * t[0] * (1. + t[0])) - 1.), rel=1e-9)    # eq 46
        assert np.sum(affinity * f / (t * np.exp(3. * t + t * t))) == pytest.approx(1., abs=1e-12)        # eq 47
        np.testing.assert_allclose(f, f0 * x, rtol=1e-12)                                                 # eq 26
        pure_state = capacity * t / (1. + t)
        assert 1. / state["loading"].sum() == pytest.approx(np.sum(x / pure_state), rel=1e-12)            # eq 29
        np.testing.assert_allclose(state["loading"], reference(f), rtol=1e-10)
        np.testing.assert_allclose(f0, reference.P0(f), rtol=1e-10)
        np.testing.assert_allclose(solution(f)[:2], state["loading"], rtol=1e-15)


@pytest.mark.parametrize("kind", MODELS)
def test_gibbs_adsorption_reciprocity_of_the_solved_loadings(kind):
    surface = model(kind)
    for f in (np.array([1.2, 3.5]), np.array([0.02, 0.4]), np.array([60., 5.])):
        step = 1e-5
        d12 = (surface([f[0], f[1] * math.exp(step)])[0] - surface([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
        d21 = (surface([f[0] * math.exp(step), f[1]])[1] - surface([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
        assert d12 == pytest.approx(d21, rel=1e-6)
        assert d12 < 0


@pytest.mark.parametrize("kind", MODELS)
def test_limits(kind):
    surface = model(kind)
    assert surface([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = surface(f)
        assert out[i] == pytest.approx(GASES[i].loading(0.8), rel=1e-13)
        assert out[1 - i] == 0. and not out[2]
        f[1 - i] = 1e-13
        assert surface(f)[i] == pytest.approx(out[i], rel=1e-9)
    # Henry limit: each loading is K_i q_mi f_i.
    f = np.array([3e-9, 7e-9])
    henry = np.array([math.exp(g.log_affinity) * g.capacity for g in GASES])
    np.testing.assert_allclose(surface(f)[:2], henry * f, rtol=1e-6)
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = model(kind, (GASES[0], GASES[0]))
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * GASES[0].loading(1.2), rtol=1e-10)
    # Component order.
    swapped = model(kind, GASES[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], surface([0.6, 2.])[:2], rtol=1e-10)
    # The coverage stays below one at a large fugacity, and a loading below the smallest double is zero.
    q1, q2, _ = surface([1e12, 1e12])
    assert 0.75 < q1 / GASES[0].capacity + q2 / GASES[1].capacity < 1.
    assert surface([1e-320, 5.])[1] == pytest.approx(GASES[1].loading(5.), rel=1e-12)


def test_range_flags():
    # Scaled-particle isotherm: a partial fugacity outside the pure-component data.
    surface = model(ScaledParticleMixture)
    assert surface([30., 1.])[2] and surface([1., 1e-4])[2] and not surface([3., 1.])[2]
    # Ideal adsorbed solution: a pure reference fugacity outside the pure-component data, as for the other IAST workflows.
    solution = model(ModifiedLangmuirIAS)
    assert not solution([0.02, 0.01])[2]
    assert solution([15., 15.])[2] and solution([1e-4, 1e-4])[2]
    assert solution([30., 0.])[2] and not solution([3., 0.])[2]


def test_equal_capacities_make_the_two_models_equal():
    # With one capacity the mixture is ideal: x_i is proportional to K_i f_i, and the total is one pure-component isotherm.
    gases = (ModifiedLangmuir(math.log(2.0), 1.7), ModifiedLangmuir(math.log(0.3), 1.7))
    f = np.array([0.4, 2.2])
    spt, ias = model(ScaledParticleMixture, gases)(f), model(ModifiedLangmuirIAS, gases)(f)
    np.testing.assert_allclose(spt[:2], ias[:2], rtol=1e-11)
    weight = np.array([2.0, 0.3]) * f
    assert spt[0] / (spt[0] + spt[1]) == pytest.approx(weight[0] / weight.sum(), rel=1e-11)
    assert spt[0] + spt[1] == pytest.approx(ModifiedLangmuir(0., 1.7).loading(weight.sum()), rel=1e-11)


def test_conditions_of_figure_6_of_the_paper():
    # y_1 = 0.5, K_1 / K_2 = 0.1 and q_m1 / q_m2 = 3: gas 2 is the larger molecule with the larger affinity.
    # The paper states that the two models are almost equal (Figure 6). C_T is taken as K_1 (c_1 + c_2).
    gases = (ModifiedLangmuir(0., 3.), ModifiedLangmuir(math.log(10.), 1.))
    capacity = np.array([3., 1.])
    total = np.array([0.01, 0.03, 0.1, 0.3, 1., 3., 5., 10., 25., 50., 75., 100., 125.])
    spt = np.array([model(ScaledParticleMixture, gases)([.5 * c, .5 * c])[:2] for c in total]) / capacity
    ias = np.array([model(ModifiedLangmuirIAS, gases)([.5 * c, .5 * c])[:2] for c in total]) / capacity
    assert np.abs(spt - ias).max() < 0.01
    assert np.abs(spt[:, 0] / ias[:, 0] - 1.).max() < 0.025
    for coverage in (spt, ias):
        # The coverage of the larger molecule has a maximum. The smaller molecule replaces it at high loading.
        peak = int(np.argmax(coverage[:, 1]))
        assert 0 < peak < len(total) - 1 and coverage[peak, 1] > 5. * coverage[-1, 1]
        assert coverage[0, 1] > coverage[0, 0] and coverage[-1, 0] > coverage[-1, 1]
        assert coverage[-1, 0] == pytest.approx(0.5, abs=0.01)                # read from the graph


@pytest.mark.parametrize("workflow", sorted(IDS))
def test_training_recovers_parameters(workflow):
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    trained = train(workflow, pure)
    for fitted, gas in zip(trained.pure, GASES):
        assert fitted.log_affinity == pytest.approx(gas.log_affinity, abs=1e-6)
        assert fitted.capacity == pytest.approx(gas.capacity, rel=1e-6)
    kind = ScaledParticleMixture if workflow == "Franses_SPT" else ModifiedLangmuirIAS
    assert isinstance(trained, kind)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model(kind)([0.6, 2.])[:2], rtol=1e-6)
    np.testing.assert_allclose(trained.windows, WINDOWS)
    # A zero origin in the data and the order of the points do not change the fit.
    f = np.concatenate(([0.], PRESSURES[::-1]))
    again = fit_pure(f, GASES[0].loading(f))
    assert again.capacity == pytest.approx(GASES[0].capacity, rel=1e-6)


def test_bad_input_is_rejected():
    for kind in MODELS:
        with pytest.raises(ValueError, match="nonnegative"):
            model(kind)([0.2, -0.1])
        with pytest.raises(ValueError, match="nonnegative"):
            model(kind)([0.2, math.nan])
        with pytest.raises(ValueError, match="nonnegative"):
            model(kind)([0.2, 0.1, 0.3])
    with pytest.raises(ValueError, match="two positive"):
        model(ModifiedLangmuirIAS).state([0.2, 0.])
    with pytest.raises(ValueError, match="coverage limit"):
        model(ScaledParticleMixture).log_fugacity(np.array([2., 1.]))
    with pytest.raises(ValueError, match="q_m > 0"):
        ModifiedLangmuir(0., -1.)
    with pytest.raises(ValueError, match="nonnegative"):
        GASES[0].loading(-1.)
    with pytest.raises(ValueError, match="Four distinct"):
        train("Franses_SPT", [(np.array([1., 2., 3.]), np.array([.3, .5, .7]))] * 2)
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        train("Franses_SPT", [(np.array([0., 1., 2., 3., 4.]), np.array([.1, .3, .5, .7, .8]))] * 2)
    with pytest.raises(ValueError, match="does not identify"):
        train("Franses_MLIAS", [(PRESSURES, 0.01 * PRESSURES)] * 2)
    with pytest.raises(ValueError, match="Two pure"):
        train("Franses_MLIAS", [(PRESSURES, GASES[0].loading(PRESSURES))])
    with pytest.raises(ValueError, match="Unknown"):
        train("Franses", [])
