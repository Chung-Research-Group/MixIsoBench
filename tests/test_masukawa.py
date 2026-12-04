import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import PureIsotherm
from mixture_isotherms.equal_loading.masukawa import MasukawaKobayashi, fit_model, train, xi_deviation

PRESSURES = np.geomspace(1e-3, 20., 25)
TOTH = [PureIsotherm("T", (3.0, 2.0, 0.6)), PureIsotherm("T", (2.2, 9.0, 0.8))]
ALPHA = 1. / 1.38                                    # Table 2 of the paper at 25 C, methane (1) and ethane (2)
STATES = np.array([[0.1, 0.9], [0.3, 0.7], [0.5, 0.5], [0.7, 0.3], [0.9, 0.1], [2., 3.], [4., 1.]])


class Film:
    """Pure gas of the mobile (eq 5a) or immobile (eq 21 for one gas) film of the paper.

    The adsorptive energy is E(theta) / kT = e1 theta + e2 theta**2. size is b (mobile) or m (immobile),
    extent is V or M, and constant holds the terms that do not depend on the loading.
    """

    def __init__(self, kind, size, extent, energy, constant):
        self.kind, self.size, self.extent, self.energy, self.constant = kind, size, extent, energy, constant
        self.capacity = extent / size
        self.henry = extent * math.exp(-constant)

    def energy_terms(self, theta):
        e1, e2 = self.energy
        return e1 * theta + e2 * theta ** 2, e1 + 2. * e2 * theta          # E / kT and its derivative

    def log_fugacity(self, loading):
        theta = self.size * loading / self.extent
        value, slope = self.energy_terms(theta)
        if self.kind == "mobile":                                           # eq 5a
            free = self.extent - self.size * loading
            body = -math.log(free) + self.size * loading / free
        else:                                                               # eq 21 with N_2 = 0
            body = -self.size * math.log(self.extent - self.size * loading) + (self.size - 1.) * math.log(self.extent)
        return math.log(loading) + body - (value + theta * slope) + self.constant

    def at_loading(self, loading):
        theta = self.size * loading / self.extent
        _, slope = self.energy_terms(theta)
        if self.kind == "mobile":
            potential = loading / (1. - theta)
        else:
            potential = loading - self.extent * (theta + math.log1p(-theta))
        return self.log_fugacity(loading), potential - self.extent / self.size * theta ** 2 * slope


def film_mixture(kind, gases, extent, loading):
    """ln f_1 and ln f_2 of the mixture: eqs 5 and 6 (mobile) or 21 and 22 (immobile) of the paper."""
    sizes = np.array([gas.size for gas in gases])
    theta = sizes @ loading / extent                                        # eq 2 or 17
    values, slopes = zip(*(gas.energy_terms(theta) for gas in gases))
    shared = loading @ np.array(slopes)                                     # N_1 E_1' + N_2 E_2'
    out = []
    for gas, n, value in zip(gases, loading, values):
        if kind == "mobile":
            free = extent - sizes @ loading
            body = -math.log(free) + gas.size * loading.sum() / free
        else:
            body = -gas.size * math.log(extent - sizes @ loading) + (gas.size - 1.) * math.log(extent)
        out.append(math.log(n) + body - (value + gas.size / extent * shared) + gas.constant)
    return np.array(out)


def films(kind):
    extent = 10.
    return [Film(kind, 1.0, extent, (0.8, -0.5), 0.3), Film(kind, 1.6, extent, (-0.4, 1.1), -0.7)], extent


@pytest.mark.parametrize("kind", ["mobile", "immobile"])
def test_film_helpers_have_the_spreading_pressure_of_their_isotherm(kind):
    for gas in films(kind)[0]:
        loading = 0.55 * gas.capacity
        step = 1e-6
        integral = quad(lambda n: n * (gas.log_fugacity(n + step) - gas.log_fugacity(n - step)) / (2 * step),
                        1e-5, loading, epsabs=1e-9, epsrel=1e-9)[0] + 1e-5
        assert gas.at_loading(loading)[1] == pytest.approx(integral, rel=1e-6)
        assert math.exp(gas.log_fugacity(1e-9)) == pytest.approx(1e-9 / gas.henry, rel=1e-6)


@pytest.mark.parametrize("kind", ["mobile", "immobile"])
@pytest.mark.parametrize("loading", [(0.8, 1.9), (3.0, 0.4), (0.05, 0.02), (1.5, 4.5)])
def test_correlation_is_exact_for_the_partition_functions_of_the_paper(kind, loading):
    # Eqs 5 and 6 (mobile) and 21 and 22 (immobile), with adsorptive energies that depend on the coverage.
    gases, extent = films(kind)
    model = MasukawaKobayashi(gases, gases[0].size / gases[1].size)        # alpha = b_1 / b_2 or m_1 / m_2
    loading = np.array(loading)
    np.testing.assert_allclose(model.log_fugacity(loading), film_mixture(kind, gases, extent, loading),
                               rtol=1e-11, atol=1e-11)
    # The inverse calculation returns the loadings.
    np.testing.assert_allclose(model(np.exp(film_mixture(kind, gases, extent, loading))), loading, rtol=1e-8)


def xi_by_integration(model, nstar):
    """Xi(N*) = (1 / N*) integral of [g_1 - alpha g_2] dN*, with g_i = ln(f_i0 / N_i0) at equal coverage."""
    def integrand(n):
        g1 = model.pure[0].at_loading(n)[0] - math.log(n)
        g2 = model.pure[1].at_loading(model.alpha * n)[0] - math.log(model.alpha * n)
        return g1 - model.alpha * g2
    return quad(integrand, 0., nstar, epsabs=1e-13, epsrel=1e-13)[0] / nstar


@pytest.mark.parametrize("loading", [(0.4, 0.9), (1.2, 0.3), (0.02, 0.01)])
def test_code_agrees_with_eqs_7_12a_and_13a(loading):
    model = MasukawaKobayashi(TOTH, ALPHA)
    q = np.array(loading)
    nstar = q[0] + q[1] / ALPHA                                             # eq 14
    assert model.xi(nstar) == pytest.approx(xi_by_integration(model, nstar), rel=1e-9, abs=1e-10)
    step = 1e-4 * nstar
    slope = (xi_by_integration(model, nstar + step) - xi_by_integration(model, nstar - step)) / (2 * step)
    pure1 = model.pure[0].at_loading(nstar)[0] - math.log(nstar)            # ln(f_10 / N_10) at N_10 = N*
    pure2 = model.pure[1].at_loading(ALPHA * nstar)[0] - math.log(ALPHA * nstar)
    printed = np.array([math.log(q[0]) + pure1 - q[1] / ALPHA * slope,     # eq 12a
                        math.log(q[1]) + pure2 + q[0] / ALPHA * slope])    # eq 13a
    logf = model.log_fugacity(q)
    np.testing.assert_allclose(logf, printed, atol=2e-7)
    # Eq 7: the group of the mixture is the function Xi of N* alone.
    group = logf[0] - math.log(q[0]) - ALPHA * (logf[1] - math.log(q[1]))
    assert group == pytest.approx(model.xi(nstar), abs=1e-11)
    other = np.array([0.3 * nstar, ALPHA * 0.7 * nstar])                    # another composition, the same N*
    logf = model.log_fugacity(other)
    assert logf[0] - math.log(other[0]) - ALPHA * (logf[1] - math.log(other[1])) == pytest.approx(group, abs=1e-11)


@pytest.mark.parametrize("fugacity", [(0.3, 0.7), (2., 5.), (20., 20.), (200., 5.), (1e-6, 1e-6)])
def test_loadings_at_given_fugacities(fugacity):
    model = MasukawaKobayashi(TOTH, ALPHA)
    state = model.state(fugacity)
    np.testing.assert_allclose(np.exp(model.log_fugacity(state["n"])), fugacity, rtol=1e-8)
    assert state["nstar"] == pytest.approx(state["n"][0] + state["n"][1] / ALPHA, rel=1e-12)
    # The reference states are the pure gases at the coverage of the mixture.
    assert TOTH[0].loading(state["P0"][0]) == pytest.approx(state["nstar"], rel=1e-9)
    assert TOTH[1].loading(state["P0"][1]) == pytest.approx(ALPHA * state["nstar"], rel=1e-9)


def test_henry_and_pure_limits():
    model = MasukawaKobayashi(TOTH, ALPHA)
    low = np.array([2e-10, 5e-10])
    np.testing.assert_allclose(model(low), np.array([3.0 * 2.0, 2.2 * 9.0]) * low, rtol=1e-4)
    for i, gas in enumerate(TOTH):
        f = np.zeros(2)
        f[i] = 1.3
        state = model.state(f)
        assert state["n"][i] == pytest.approx(gas.loading(1.3), rel=1e-12)
        assert state["n"][1 - i] == 0. and math.isnan(state["P0"][1 - i])
        f[1 - i] = 1e-10
        assert model(f)[i] == pytest.approx(gas.loading(1.3), rel=1e-6)
    assert model.state([0., 0.])["n"].tolist() == [0., 0.]


def test_equal_gases_and_component_order():
    same = MasukawaKobayashi([TOTH[0], TOTH[0]], 1.)
    np.testing.assert_allclose(same([0.3, 0.9]), np.array([0.25, 0.75]) * TOTH[0].loading(1.2), rtol=1e-9)
    f = np.array([0.6, 1.9])
    direct = MasukawaKobayashi(TOTH, ALPHA)(f)
    swapped = MasukawaKobayashi(TOTH[::-1], 1. / ALPHA)(f[::-1])
    np.testing.assert_allclose(swapped[::-1], direct, rtol=1e-9)


@pytest.mark.parametrize("fugacity", [(0.3, 0.7), (2., 5.), (30., 0.5)])
def test_reciprocity_of_the_loadings(fugacity):
    model = MasukawaKobayashi(TOTH, ALPHA)
    f, step = np.array(fugacity), 1e-5
    up, down = math.exp(step), math.exp(-step)
    dq1 = (model(f * [1., up])[0] - model(f * [1., down])[0]) / (2 * step)
    dq2 = (model(f * [up, 1.])[1] - model(f * [down, 1.])[1]) / (2 * step)
    assert dq1 == pytest.approx(dq2, rel=1e-6)


def test_state_at_the_capacity_limit_has_no_solution():
    # alpha q_1 = 2.174 is below the pure-component loading of gas 2 at this fugacity (2.193).
    model = MasukawaKobayashi(TOTH, ALPHA)
    assert TOTH[1].loading(200.) > ALPHA * TOTH[0].parameters[0]
    with pytest.raises(ValueError, match="no solution"):
        model.state([5., 200.])
    with pytest.raises(ValueError, match="capacity"):
        model.log_fugacity([2.5, 1.0])


def test_fit_recovers_the_size_ratio():
    truth = MasukawaKobayashi(TOTH, ALPHA)
    q = np.array([truth(state) for state in STATES])
    fitted = fit_model(TOTH, (STATES, q))
    assert fitted.alpha == pytest.approx(ALPHA, rel=1e-8)
    assert xi_deviation(fitted, (STATES, q)) < 1e-9
    # The scatter of the points of eq 7, the criterion of the paper, is larger for another alpha.
    assert xi_deviation(MasukawaKobayashi(TOTH, 1.), (STATES, q)) > 1e-3
    reverse = fit_model(TOTH[::-1], (STATES[:, ::-1], q[:, ::-1]))
    assert reverse.alpha == pytest.approx(1. / ALPHA, rel=1e-8)


def test_trained_workflow_reproduces_generated_data():
    truth = MasukawaKobayashi(TOTH, ALPHA)
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in TOTH]
    q = np.array([truth(state) for state in STATES])
    predict = train("Masukawa", pure, calibration=(STATES, q))
    assert predict.model.alpha == pytest.approx(ALPHA, rel=1e-3)
    state = np.array([0.2, 0.1])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), truth(state), rtol=1e-4)
    assert not outside
    # Pure gas 1 at the coverage of this mixture needs a fugacity of 48.5 bar, above its fitted range.
    assert truth.state([0.9, 2.2])["P0"][0] == pytest.approx(48.52, rel=1e-3)
    assert predict([0.9, 2.2])[2]
    assert predict([0.5, 0.])[:2] == pytest.approx((TOTH[0].loading(0.5), 0.), rel=1e-5)
    reverse = train("Masukawa", pure[::-1], calibration=(STATES[:, ::-1], q[:, ::-1]))
    np.testing.assert_allclose(reverse(state[::-1])[:2][::-1], (q1, q2), rtol=1e-5)


def test_rejects_bad_input():
    pure = [(PRESSURES, np.array([gas.loading(p) for p in PRESSURES])) for gas in TOTH]
    with pytest.raises(ValueError, match="Unknown"):
        train("Masukawa_X", pure)
    with pytest.raises(ValueError, match="Two pure"):
        train("Masukawa", pure[:1])
    with pytest.raises(ValueError, match="binary calibration"):
        train("Masukawa", pure)
    with pytest.raises(ValueError, match="Four distinct"):
        train("Masukawa", [(PRESSURES[:3], pure[0][1][:3]), pure[1]], calibration=([[1., 1.]], [[1., 1.]]))
    with pytest.raises(ValueError, match="positive calibration loading"):
        fit_model(TOTH, ([[1., 1.], [2., 1.]], [[1., 0.], [2., 0.]]))
    with pytest.raises(ValueError, match="alpha"):
        MasukawaKobayashi(TOTH, 0.)
    with pytest.raises(ValueError, match="Langmuir and Toth"):
        MasukawaKobayashi([PureIsotherm("DSL", (1., 1., 1., .1)), TOTH[1]], 1.)
    with pytest.raises(ValueError, match="nonnegative fugacities"):
        MasukawaKobayashi(TOTH, 1.).state([1., -1.])
    with pytest.raises(ValueError, match="positive loadings"):
        MasukawaKobayashi(TOTH, 1.).log_fugacity([1., 0.])
