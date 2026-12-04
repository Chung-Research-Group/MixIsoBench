import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.fastias import MONOTONE_VARIANCE, OBrienMyers, fastias_state, fit_obrien_myers, train

PRESSURES = np.geomspace(1e-3, 20., 25)
GASES = [OBrienMyers(2.2, 1.25, 1.4), OBrienMyers(3.1, 0.25, 0.7)]


def printed_loading(eta, m, sigma):
    """Eq 4 of O'Brien and Myers (1985)."""
    return m * (eta / (1. + eta) + sigma ** 2 * eta * (1. - eta) / (2. * (1. + eta) ** 3))


def printed_spreading(eta, m, sigma):
    """Eq 6 of O'Brien and Myers (1985)."""
    return m * (math.log(1. + eta) + sigma ** 2 * eta / (2. * (1. + eta) ** 2))


def printed_slope(eta, m, sigma):
    """Eq 38 of O'Brien and Myers (1988), dn / d eta."""
    return m * (1. / (1. + eta) ** 2 + .5 * sigma ** 2 * (1. - 4. * eta + eta ** 2) / (1. + eta) ** 4)


def system(rows):
    """Rows of (m in mol/kg, 100 K in 1/kPa, sigma) as in Table I of Moon and Tien (1987)."""
    return [OBrienMyers(m, k * 1e-2, sigma ** 2) for m, k, sigma in rows]


# Table I of Moon and Tien (1987), equal to Table III of O'Brien and Myers (1988).
SYSTEM_1 = system([(5., 1., 1.2), (4., .5, 1.1), (3., .09, .8)])
SYSTEM_2 = system([(5., 1., 1.2), (2., .6, 1.1), (3., .09, .8), (7., 10., .9), (2., 6., 1.)])
SYSTEM_3 = system([(5., 1., 1.2), (3., .6, 1.1), (4., .09, .8), (2., 1., 1.2), (3.5, .3, 1.), (4., .1, 1.1),
                   (2., 1.5, 1.2), (2.5, .1, 1.15), (4., .01, 1.), (5.5, .6, 1.)])


def moon_tien(pure, partial, tolerance=1e-10, limit=500):
    """Case 1 of Moon and Tien (1987): Figure 1 with eqs 38 to 42, 45 to 48, 63 and 64. One unknown."""
    m = np.array([gas.capacity for gas in pure])
    k = np.array([gas.affinity for gas in pure])
    variance = np.array([gas.variance for gas in pure])
    largest = int(np.argmax(m))
    eta = k[largest] * partial.sum()                                                        # eq 64
    spreading = m[largest] * (math.log1p(eta) + variance[largest] * eta / (2. * (1. + eta) ** 2))    # eq 63
    correction, previous = np.zeros(len(pure)), None
    for _ in range(limit):
        growth = np.exp(spreading / m - correction)
        value = 1. - np.sum(k * partial / (growth - 1.))                                    # eq 47
        slope = np.sum(k * partial * growth / (m * (growth - 1.) ** 2))                     # eq 48
        new = spreading - value / slope                                                     # eqs 45 and 46
        spreading = new if new > 0 else spreading / 2.
        eta = np.exp(spreading / m - correction) - 1.                                       # eq 39
        correction = variance * eta / (2. * (1. + eta) ** 2)                                # eq 41
        if previous is not None and np.sum(np.abs((eta - previous) / eta)) < tolerance:
            break
        previous = eta
    x = k * partial / eta                                                                   # eq 42
    pure_loading = m * eta / (1. + eta) * (1. + variance * (1. - eta) / (2. * (1. + eta) ** 2))      # eqs 38, 40
    return x, 1. / np.sum(x / pure_loading)


def test_closed_forms_agree_with_the_printed_equations():
    isotherm = OBrienMyers(3.0, 2.5, 1.1927 ** 2)
    assert isotherm.sigma == pytest.approx(1.1927)
    for fugacity in (1e-6, 0.05, 0.4, 2.0, 500.0):
        eta = 2.5 * fugacity
        loading, slope, potential = isotherm.evaluate_log(math.log(fugacity))
        assert loading == pytest.approx(printed_loading(eta, 3.0, 1.1927), rel=1e-12)
        assert potential == pytest.approx(printed_spreading(eta, 3.0, 1.1927), rel=1e-12)
        assert slope == pytest.approx(eta * printed_slope(eta, 3.0, 1.1927), rel=1e-11)
        assert isotherm.loading(fugacity) == pytest.approx(loading, rel=1e-13)
        assert isotherm.spreading_pressure(fugacity) == potential
        integral = quad(lambda v: isotherm.loading(math.exp(v)), -60., math.log(fugacity),
                        epsabs=1e-13, epsrel=1e-12, limit=400)[0]
        assert potential == pytest.approx(integral, rel=1e-9)
    assert isotherm.evaluate_log(-math.inf) == (0., 0., 0.)
    assert isotherm.spreading_pressure(0.) == 0.


def test_henry_limit_and_saturation():
    isotherm = OBrienMyers(3.0, 2.5, 1.6)
    assert isotherm.henry == pytest.approx(3.0 * 2.5 * (1. + 1.6 / 2.))      # eq 29
    assert isotherm.loading(1e-10) / 1e-10 == pytest.approx(isotherm.henry, rel=1e-8)
    assert isotherm.loading(1e12) == pytest.approx(3.0, rel=1e-9)


def test_zero_variance_is_langmuir():
    langmuir = PureIsotherm("L", (3.0, 2.5))
    np.testing.assert_allclose(OBrienMyers(3.0, 2.5, 0.).evaluate_log(math.log(0.7)),
                               langmuir.evaluate_log(math.log(0.7)), rtol=1e-13)


def test_monotone_range_of_the_variance():
    grid = np.geomspace(1e-9, 1e9, 20001)
    assert MONOTONE_VARIANCE == 4.
    for variance in (0., 1., 3.9, 4.):
        isotherm = OBrienMyers(2.0, 1.0, variance)
        assert np.all(np.diff(isotherm.loading(grid)) > 0)
        # The smallest slope is at eta = 1: dn / d ln f = (m / 4) (1 - sigma**2 / 4).
        assert isotherm.evaluate_log(0.)[1] == pytest.approx(.5 * (1. - variance / 4.), abs=1e-15)
    # Eq 4 as printed decreases around eta = 1 for a larger sigma.
    assert printed_slope(1., 2.0, math.sqrt(4.5)) < 0
    assert printed_loading(1.3, 2.0, math.sqrt(4.5)) < printed_loading(0.8, 2.0, math.sqrt(4.5))
    with pytest.raises(ValueError, match="sigma"):
        OBrienMyers(2.0, 1.0, 4.01)


def test_fit_recovers_parameters():
    for truth in (OBrienMyers(2.2, 1.25, 1.4), OBrienMyers(5.0, 40., 3.9)):
        fitted = fit_obrien_myers(PRESSURES, truth.loading(PRESSURES))
        np.testing.assert_allclose((fitted.capacity, fitted.affinity, fitted.variance),
                                   (truth.capacity, truth.affinity, truth.variance), rtol=1e-6)


def test_fit_stays_in_the_monotone_range():
    # Two sites with very different affinities. A fit without the bound gives sigma**2 = 5.7.
    loading = 300. * PRESSURES / (1. + 300. * PRESSURES) + .3 * PRESSURES / (1. + .3 * PRESSURES)
    fitted = fit_obrien_myers(PRESSURES, loading)
    assert fitted.variance == pytest.approx(MONOTONE_VARIANCE, abs=1e-6)
    assert fitted.variance <= MONOTONE_VARIANCE
    assert np.all(np.diff(fitted.loading(np.geomspace(1e-8, 1e8, 4001))) > 0)


def test_table_2_of_the_1985_paper():
    # Table I: ethane, ethylene and methane on activated carbon at 301.4 K (m in mmol/g, K in 1/kPa, sigma).
    ethane = OBrienMyers(5.639, 1.0186e-2, 1.1927 ** 2)
    ethylene = OBrienMyers(5.900, 6.4428e-3, 1.1737 ** 2)
    methane = OBrienMyers(5.721, 9.0023e-4, 0.8231 ** 2)
    pure = [methane, ethane, ethylene]
    # Table II: P in kPa, gas mole fractions, then the FastIAS values in parentheses (x1, x2, x3, n_t).
    rows = [(339.2, (0.624, 0.174, 0.202), (0.134, 0.484, 0.382), 3.078),
            (124.1, (0.200, 0.192, 0.608), (0.024, 0.312, 0.664), 2.632),
            (131.7, (0.230, 0.520, 0.250), (0.025, 0.736, 0.239), 2.790)]
    for pressure, y, x, total in rows:
        state = fastias_state(pure, pressure * np.array(y))
        np.testing.assert_allclose(state["x"], x, atol=1e-3)
        assert state["n"].sum() == pytest.approx(total, abs=1.5e-3)
        assert state["x"].sum() == pytest.approx(1., abs=1e-12)
        assert state["iterations"] <= 6          # the paper reports five iterations


def test_sample_calculations_of_moon_and_tien():
    # Table III of Moon and Tien (1987), cases I-1, II-1 and III-1 at P = 300 kPa. Two printed values do not
    # agree with the sum of the mole fractions: x3 = 0.0376 in I-1 and x1 = 0.3129 in III-1. The calculation
    # gives 0.00376 and 0.3219; these values replace them here.
    cases = [(SYSTEM_1, (.6, .3, .1), (0.8666, 0.1297, 0.0038), 3.065),
             (SYSTEM_2, (.2, .2, .2, .3, .1), (0.0235, 0.0001, 0.0002, 0.9757, 0.0005), 6.063),
             (SYSTEM_3, (.1, .1, .1, .2, .1, .05, .05, .05, .05, .2),
              (0.3219, 0.0698, 0.0164, 0.0926, 0.0459, 0.0102, 0.0347, 0.0040, 0.0010, 0.4037), 2.3050)]
    for pure, y, x, total in cases:
        state = fastias_state(pure, 300. * np.array(y))
        np.testing.assert_allclose(state["x"], x, atol=1e-4)
        assert state["n"].sum() == pytest.approx(total, abs=6e-4)
    # Case I-2 gives y and P = 1193 kPa for x = (0.6, 0.3, 0.1) and n_t = 3.0. The reverse calculation
    # returns the specification within the four printed digits. P = 1193 is also case I-2a of the 1988 paper.
    state = fastias_state(SYSTEM_1, 1193. * np.array([0.1094, 0.1833, 0.7073]))
    np.testing.assert_allclose(state["x"], (.6, .3, .1), atol=5e-4)
    assert state["n"].sum() == pytest.approx(3.0, abs=1e-3)


def test_single_equation_iteration_of_moon_and_tien_gives_the_same_state():
    for pure, y in ((SYSTEM_1, (.6, .3, .1)), (SYSTEM_2, (.2, .2, .2, .3, .1)), (GASES, (.3, .7))):
        partial = 300. * np.array(y) if pure is not GASES else np.array([0.6, 1.9])
        x, total = moon_tien(pure, partial)
        state = fastias_state(pure, partial)
        np.testing.assert_allclose(x, state["x"], rtol=1e-9)
        assert total == pytest.approx(state["n"].sum(), rel=1e-9)


def test_solution_satisfies_the_printed_equations():
    partial = np.array([0.6, 1.9])
    state = fastias_state(GASES, partial)
    eta = np.array([gas.affinity for gas in GASES]) * state["P0"]
    spreading = [printed_spreading(e, gas.capacity, gas.sigma) for e, gas in zip(eta, GASES)]
    assert spreading[0] == pytest.approx(spreading[1], rel=1e-12)                             # eq 14
    assert sum(gas.affinity * f / e for gas, f, e in zip(GASES, partial, eta)) == pytest.approx(1., abs=1e-12)
    pure_loading = [printed_loading(e, gas.capacity, gas.sigma) for e, gas in zip(eta, GASES)]
    assert 1. / state["n"].sum() == pytest.approx(sum(state["x"] / pure_loading), rel=1e-12)  # eq 3
    np.testing.assert_allclose(state["x"], partial / state["P0"], rtol=1e-12)                 # eq 1
    assert state["psi"] == pytest.approx(spreading[0], rel=1e-12)


def test_fastias_equals_the_bracketed_iast_solver():
    reference = IASTModel(GASES)
    for state in ([0.6, 1.9], [1e-6, 3e-5], [40., 0.02], [1e-4, 800.], [3e3, 5e3]):
        np.testing.assert_allclose(fastias_state(GASES, state)["n"], reference.state(state)["n"], rtol=1e-9)
        np.testing.assert_allclose(fastias_state(GASES, state)["P0"], reference.state(state)["P0"], rtol=1e-9)
    rng = np.random.default_rng(7)
    for _ in range(200):
        gases = [OBrienMyers(10 ** rng.uniform(-.5, 1.), 10 ** rng.uniform(-3, 3), rng.uniform(0, 4))
                 for _ in range(2)]
        state = 10 ** rng.uniform(-6, 3, 2)
        np.testing.assert_allclose(fastias_state(gases, state)["n"], IASTModel(gases).state(state)["n"],
                                   rtol=1e-9, atol=1e-300)


def test_pure_limit_henry_limit_identical_gases_and_order():
    first, second = GASES
    state = fastias_state(GASES, [0.8, 0.])
    np.testing.assert_allclose(state["n"], (first.loading(0.8), 0.), rtol=1e-13)
    assert state["iterations"] == 0 and state["P0"][0] == 0.8 and math.isnan(state["P0"][1])
    np.testing.assert_allclose(fastias_state(GASES, [0.8, 1e-12])["n"][0], first.loading(0.8), rtol=1e-9)
    np.testing.assert_allclose(fastias_state(GASES, [0., 0.])["n"], (0., 0.))
    # Henry limit: each gas has the loading of its own Henry constant (eq 29).
    np.testing.assert_allclose(fastias_state(GASES, [1e-9, 2e-9])["n"],
                               (first.henry * 1e-9, second.henry * 2e-9), rtol=1e-7)
    # Identical gases share the loading of the pure-component isotherm at the total fugacity.
    np.testing.assert_allclose(fastias_state([first, first], [0.3, 0.9])["n"],
                               np.array([0.25, 0.75]) * first.loading(1.2), rtol=1e-10)
    np.testing.assert_allclose(fastias_state(GASES[::-1], [1.9, 0.6])["n"][::-1],
                               fastias_state(GASES, [0.6, 1.9])["n"], rtol=1e-10)


def test_loadings_are_reciprocal():
    logf, step = np.log([0.6, 1.9]), 1e-5

    def loading(shift_1, shift_2):
        return fastias_state(GASES, np.exp(logf + (shift_1, shift_2)))["n"]

    cross_12 = (loading(0., step)[0] - loading(0., -step)[0]) / (2. * step)
    cross_21 = (loading(step, 0.)[1] - loading(-step, 0.)[1]) / (2. * step)
    assert cross_12 == pytest.approx(cross_21, rel=1e-6)
    assert cross_12 < 0


def test_train_refits_generated_data_and_flags_extrapolation():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    predict = train("IAST_OM", pure)
    state = np.array([0.6, 1.9])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), IASTModel(GASES).state(state)["n"], rtol=1e-6)
    assert not outside
    assert predict([15., 15.])[2]
    np.testing.assert_allclose(predict([0.8, 0.])[:2], (GASES[0].loading(0.8), 0.), rtol=1e-6)
    np.testing.assert_allclose(train("IAST_OM", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-8)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_obrien_myers([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        fit_obrien_myers([0., 1., 2., 3., 4.], [.1, .3, .5, .6, .7])
    with pytest.raises(ValueError, match="m > 0"):
        OBrienMyers(-1., 1., 1.)
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    with pytest.raises(ValueError, match="Two pure"):
        train("IAST_OM", [(PRESSURES, GASES[0].loading(PRESSURES))])
    with pytest.raises(ValueError, match="nonnegative"):
        fastias_state(GASES, [1., -1.])
    with pytest.raises(ValueError, match="nonnegative"):
        fastias_state(GASES, [1., 2., 3.])
    # Equal spreading pressure needs K f0 = exp(1000) for the gas of small capacity.
    with pytest.raises(ValueError, match="double precision"):
        fastias_state([OBrienMyers(20., 1., 0.), OBrienMyers(0.1, 1., 0.)], [150., 1.])
