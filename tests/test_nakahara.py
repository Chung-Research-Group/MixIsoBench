import math

import numpy as np
import pytest

from mixture_isotherms.surface_eos.nakahara import (OFFSETS, GaussianHillDeBoer, RankMatchedHillDeBoer, fit_pure,
                                                    hill_de_boer, matched_patches, paper_patch_counts, patch_coverages,
                                                    patch_weights, train)

BOLTZMANN = 1.380649e-16          # erg/K
TEMPERATURE = 303.15
MMHG = 1.01325 / 760.             # bar
# Table 1: gamma, Kbar (mmHg), q_s (mg/g), alpha (1e-30 erg cm2 / molecule**2), beta (1e-16 cm2 / molecule).
TABLE_1 = {"ethylene": (3.0, 589., 126.0, 132., 20.0), "ethane": (3.0, 389., 122.1, 153., 21.7),
           "propylene": (2.0, 17.4, 131.8, 218., 25.5)}
PRESSURES = np.geomspace(1e-3, 10., 30)
WIDE = np.array([[1e-12, 1e12], [1e-12, 1e12]])


def attraction(name):
    _, _, _, alpha, beta = TABLE_1[name]
    return 2. * alpha * 1e-30 / (BOLTZMANN * TEMPERATURE * beta * 1e-16)


def table_gas(name):
    gamma, kbar, capacity, _, _ = TABLE_1[name]
    return GaussianHillDeBoer(capacity, kbar, gamma, attraction(name))       # mmHg and mg/g


def test_patch_counts_and_pairs_of_figures_3_and_4():
    ethylene, propylene = paper_patch_counts(3.0, .500), paper_patch_counts(2.0, .570)
    assert ethylene.sum() == propylene.sum() == paper_patch_counts(1.5, .496).sum() == 1000
    assert (ethylene > 0).sum() == 26 and (propylene > 0).sum() == 32
    assert list(ethylene[ethylene > 0][:13]) == [1, 2, 4, 7, 11, 18, 28, 39, 53, 68, 81, 91, 97]
    # Figure 4a: the same gamma gives the diagonal.
    k1, k2, n = matched_patches(ethylene, paper_patch_counts(3.0, .500))
    assert np.array_equal(k1, k2) and np.array_equal(n, ethylene[k1])
    # Figure 4b, ethylene (x) and propylene (y), numbered from the first division with patches.
    k1, k2, n = matched_patches(ethylene, propylene)
    first_1, first_2 = np.flatnonzero(ethylene)[0], np.flatnonzero(propylene)[0]
    pairs = {(int(a - first_1) + 1, int(b - first_2) + 1): int(round(c)) for a, b, c in zip(k1, k2, n)}
    figure = [(3, 4, 3), (4, 4, 1), (4, 5, 6), (5, 6, 9), (5, 7, 2), (6, 7, 11), (6, 8, 7), (7, 8, 12),
              (7, 9, 16), (8, 9, 10), (8, 10, 29), (9, 10, 5), (9, 11, 44), (9, 12, 4), (10, 12, 49), (10, 13, 19),
              (11, 13, 44), (11, 14, 37), (12, 14, 33), (12, 15, 58), (13, 15, 18), (13, 16, 79), (14, 17, 79),
              (14, 18, 18), (15, 18, 58), (15, 19, 33), (16, 19, 37), (16, 20, 44), (17, 20, 19), (17, 21, 49),
              (18, 21, 4), (18, 22, 44), (18, 23, 5), (19, 23, 29), (19, 24, 10), (20, 24, 16)]
    for a, b, count in figure:
        assert pairs[(a, b)] == count
    assert sum(pairs.values()) == 1000


def test_hill_de_boer_equation_2():
    for c in (0., 3.13, 6.6):
        log_ratio = np.linspace(-40., 40., 41)
        theta, slope, slope_c = hill_de_boer(log_ratio, c)
        value = np.log(theta / (1 - theta)) + theta / (1 - theta) - c * theta
        np.testing.assert_allclose(value, log_ratio, atol=1e-10)
        step = 1e-6
        np.testing.assert_allclose(slope, (hill_de_boer(log_ratio + step, c)[0]
                                           - hill_de_boer(log_ratio - step, c)[0]) / (2 * step), rtol=1e-5, atol=1e-14)
        if c:
            np.testing.assert_allclose(slope_c, (hill_de_boer(log_ratio, c + step)[0]
                                                 - hill_de_boer(log_ratio, c - step)[0]) / (2 * step),
                                       rtol=1e-5, atol=1e-14)


def test_table_1_reproduces_the_lines_of_figure_2():
    # Ethylene at 30 C: the paper gives 2 alpha / (k T beta) = 3.13 (Figure 1); Table 1 gives 3.15.
    assert attraction("ethylene") == pytest.approx(3.13, rel=.01)
    # log10 q (mg/g) of the calculated lines at log10 P (mmHg) = 1.0 and 2.0, read from Figure 2.
    readings = {"ethylene": (1.17, 1.59), "ethane": (1.25, 1.64), "propylene": (1.79, 1.94)}
    for name, values in readings.items():
        gas = table_gas(name)
        for log_p, value in zip((1., 2.), values):
            assert math.log10(gas.loading(10. ** log_p)) == pytest.approx(value, abs=.03)


def test_patch_mixture_satisfies_equation_6_as_printed():
    # Ethylene (1) and ethane (2) with the constants of Table 1, pressures in mmHg.
    names = ("ethylene", "ethane")
    alpha = np.array([TABLE_1[n][3] for n in names]) * 1e-30
    beta = np.array([TABLE_1[n][4] for n in names]) * 1e-16
    kt = BOLTZMANN * TEMPERATURE
    gases = [table_gas(n) for n in names]
    log_k = np.column_stack([g.log_affinity()[[20, 25, 30]] for g in gases])
    for total, y1 in ((20., .3), (100., .6), (50., .9)):
        p = np.array([total * y1, total * (1 - y1)])
        theta = patch_coverages(np.log(p)[None, :] - log_k, [g.attraction for g in gases], beta[0] / beta[1])
        n = theta / beta                             # molecules per cm2 of each gas
        sigma = 1. / n.sum(axis=1)
        x = n * sigma[:, None]
        beta_m = x @ beta
        for j in range(2):
            value = (np.log(np.exp(log_k[:, j]) * beta[j] * x[:, j] / ((sigma - beta_m) * p[j]))
                     + beta[j] / (sigma - beta_m)
                     - 2. / (sigma * kt) * (alpha[j] * x[:, j] + math.sqrt(alpha[0] * alpha[1]) * (1 - x[:, j])))
            np.testing.assert_allclose(value, 0., atol=1e-9)


def test_pure_limits_henry_limit_and_continuity():
    gases = (GaussianHillDeBoer(2., .5, 3., 3.1), GaussianHillDeBoer(3., 4., 1.5, 1.))
    mixture = RankMatchedHillDeBoer(gases, WIDE)
    for p in (.01, 1., 30.):
        assert mixture([p, 0.])[:2] == pytest.approx((gases[0].loading(p), 0.), rel=1e-12)
        assert mixture([0., p])[:2] == pytest.approx((0., gases[1].loading(p)), rel=1e-12)
        q1, q2, _ = mixture([p, 1e-10])
        assert q1 == pytest.approx(gases[0].loading(p), rel=1e-7) and 0. < q2 < 1e-8
    henry = [g.capacity * (patch_weights(g.gamma)[0] @ np.exp(-g.log_affinity())) for g in gases]
    for gas, value in zip(gases, henry):
        assert gas.loading(1e-13) / 1e-13 == pytest.approx(value, rel=1e-5)
    q1, q2, _ = mixture([1e-13, 2e-13])
    assert (q1 / 1e-13, q2 / 2e-13) == pytest.approx(tuple(henry), rel=1e-5)


def test_identical_gases_share_the_pure_loading_at_the_total_fugacity():
    gas = GaussianHillDeBoer(2., .5, 2., 4.)
    mixture = RankMatchedHillDeBoer((gas, gas), WIDE)
    for p in ((.2, .6), (3., 3.), (20., .5)):
        q1, q2, _ = mixture(p)
        total = gas.loading(sum(p))
        assert (q1, q2) == pytest.approx((total * p[0] / sum(p), total * p[1] / sum(p)), rel=1e-9)


def test_component_order():
    gases = (GaussianHillDeBoer(2., .5, 3., 3.1), GaussianHillDeBoer(3., 4., 1.5, 1.))
    forward, backward = RankMatchedHillDeBoer(gases, WIDE), RankMatchedHillDeBoer(gases[::-1], WIDE)
    for p in ((.3, 2.), (5., .4)):
        assert forward(p)[:2] == pytest.approx(backward(p[::-1])[:2][::-1], rel=1e-10)


def test_reciprocal_loadings_with_one_surface_area():
    gases = (GaussianHillDeBoer(2., .5, 3., 3.1), GaussianHillDeBoer(3., 4., 1.5, 1.))
    mixture = RankMatchedHillDeBoer(gases, WIDE)

    def loading(log_p):
        return np.array(mixture(np.exp(log_p))[:2])

    for p in ((.3, 2.), (5., .4)):
        base, step = np.log(p), 1e-5
        dq1 = (loading(base + [0., step]) - loading(base - [0., step]))[0] / (2 * step)
        dq2 = (loading(base + [step, 0.]) - loading(base - [step, 0.]))[1] / (2 * step)
        assert dq1 == pytest.approx(dq2, rel=1e-6)


def test_unstable_state_gives_no_result():
    # A gas close to the critical attraction with a gas without attraction: the patch mixture splits into two
    # phases on the path from the dilute state, although each pure gas has one branch.
    gases = (GaussianHillDeBoer(1., 1., 1000., 6.6), GaussianHillDeBoer(1., 1., 1000., 0.))
    mixture = RankMatchedHillDeBoer(gases, WIDE)
    q1, q2, _ = mixture([.03, .05])
    assert 0. < q1 < gases[0].loading(.03) and 0. < q2 < gases[1].loading(.05)
    with pytest.raises(ValueError):
        mixture([.05, .05])


def test_fit_recovers_generated_parameters():
    truth = GaussianHillDeBoer(2.5, .4, 2.5, 3.0)
    fitted = fit_pure(PRESSURES, truth.loading(PRESSURES))
    np.testing.assert_allclose((fitted.capacity, fitted.kbar, fitted.gamma, fitted.attraction),
                               (2.5, .4, 2.5, 3.0), rtol=1e-5)


def test_train_uses_the_pure_fits_and_the_capacity_ratio():
    gases = (GaussianHillDeBoer(2.5, .4, 2.5, 3.0), GaussianHillDeBoer(1.5, 3., 1.2, 1.5))
    pure = [(PRESSURES, g.loading(PRESSURES)) for g in gases]
    predict = train("Nakahara_HdB", pure)
    reference = RankMatchedHillDeBoer(gases, np.array([[PRESSURES[0], PRESSURES[-1]]] * 2))
    assert reference.ratio() == pytest.approx(1.5 / 2.5)
    for p in ((.2, .5), (3., 1.)):
        assert predict(p)[:2] == pytest.approx(reference(p)[:2], rel=1e-5)
        assert not predict(p)[2]
    assert predict([20., 1.])[2]
    assert OFFSETS[0] > 0 > OFFSETS[-1]


def test_bad_input():
    pure = [(PRESSURES, GaussianHillDeBoer(2., .5, 3., 2.).loading(PRESSURES))] * 2
    with pytest.raises(ValueError):
        train("Nakahara_unknown", pure)
    with pytest.raises(ValueError):
        train("Nakahara_HdB", pure[:1])
    with pytest.raises(ValueError):
        fit_pure([.1, .2, .3], [1., 1.2, 1.3])
    with pytest.raises(ValueError):
        GaussianHillDeBoer(1., 1., 2., 7.)
    with pytest.raises(ValueError):
        hill_de_boer([0.], -1.)
    predict = train("Nakahara_HdB", pure)
    for bad in ([-1., 1.], [np.nan, 1.], [1., 2., 3.]):
        with pytest.raises(ValueError):
            predict(bad)
