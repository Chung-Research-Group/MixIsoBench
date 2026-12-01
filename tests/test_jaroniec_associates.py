import numpy as np
import pytest

from mixture_isotherms.multilayer.jaroniec_associates import (AssociateBilayer, associate_coverages, bilayer_coverage,
                                                              fit_pair, train)

PRESSURES = np.geomspace(2e-3, 20., 30)
WINDOWS = np.array([[2e-3, 20.], [2e-3, 20.]])
CAPACITY = 2.8
FIRST = np.array([1.8, 0.25])       # K_A, K_B
SECOND = np.array([0.04, 0.3])      # L_A1A, L_B1B


def model(first=FIRST, second=SECOND, capacity=CAPACITY):
    return AssociateBilayer(capacity, first, second, WINDOWS)


def pure_pair(first=FIRST, second=SECOND, capacity=CAPACITY):
    return [(PRESSURES, capacity * bilayer_coverage(PRESSURES, k, l)) for k, l in zip(first, second)]


def printed_total(f, first, second, cross):
    """Eq 20 of Jaroniec (1978) with D of eq 18, written term by term. cross is (L_A1B, L_B1A)."""
    (pa, pb), (ka, kb), (laa, lbb) = f, first, second
    d = cross[0] * ka + cross[1] * kb
    upper = laa * ka * pa ** 2 + lbb * kb * pb ** 2 + d * pa * pb
    return (ka * pa + kb * pb + 2. * upper) / (1. + ka * pa + kb * pb + upper)


def test_associates_obey_the_printed_mass_action_and_totals():
    f, cross = np.array([0.7, 2.2]), (0.11, 0.02)
    c = associate_coverages(f, FIRST, SECOND, cross)
    theta = 1. - c["free"]
    assert theta == pytest.approx(c["A1"] + c["B1"] + c["A1A"] + c["B1B"] + c["A1B"] + c["B1A"], rel=1e-13)  # eq 16
    assert c["A1"] / (f[0] * (1. - theta)) == pytest.approx(FIRST[0], rel=1e-13)                             # eq 3
    assert c["B1"] / (f[1] * (1. - theta)) == pytest.approx(FIRST[1], rel=1e-13)
    assert c["A1A"] / (c["A1"] * f[0]) == pytest.approx(SECOND[0], rel=1e-13)                                # eq 14
    assert c["B1B"] / (c["B1"] * f[1]) == pytest.approx(SECOND[1], rel=1e-13)
    assert c["A1B"] / (c["A1"] * f[1]) == pytest.approx(cross[0], rel=1e-13)
    assert c["B1A"] / (c["B1"] * f[0]) == pytest.approx(cross[1], rel=1e-13)
    multilayer = c["A1"] + c["B1"] + 2. * (c["A1A"] + c["B1B"] + c["A1B"] + c["B1A"])                        # eq 19
    assert multilayer == pytest.approx(printed_total(f, FIRST, SECOND, cross), rel=1e-13)                    # eq 20


def test_component_loadings_count_the_molecules_and_sum_to_eq_29():
    f = np.array([0.7, 2.2])
    c = associate_coverages(f, FIRST, SECOND)
    count = np.array([c["A1"] + 2. * c["A1A"] + c["A1B"] + c["B1A"], c["B1"] + 2. * c["B1B"] + c["A1B"] + c["B1A"]])
    coverage = model().coverage(f)
    np.testing.assert_allclose(coverage, count, rtol=1e-13)
    lower, upper = FIRST @ f, SECOND @ f
    printed = lower * (1. + 2. * upper) / (1. + lower * (1. + upper))                                       # eq 29
    assert coverage.sum() == pytest.approx(printed, rel=1e-13)
    # Eq 28 in eq 20: L_A1B = L_B1B and L_B1A = L_A1A.
    assert printed == pytest.approx(printed_total(f, FIRST, SECOND, (SECOND[1], SECOND[0])), rel=1e-13)
    q1, q2, outside = model()(f)
    np.testing.assert_allclose((q1, q2), CAPACITY * count, rtol=1e-13)
    assert not outside


def test_loadings_are_derivatives_of_the_site_partition_function():
    f, step = np.array([0.7, 2.2]), 1e-6

    def log_xi(p):
        return np.log(1. + (FIRST @ p) * (1. + SECOND @ p))

    for i in range(2):
        up, down = f.copy(), f.copy()
        up[i] *= np.exp(step)
        down[i] *= np.exp(-step)
        assert model().coverage(f)[i] == pytest.approx((log_xi(up) - log_xi(down)) / (2 * step), rel=1e-8)


def test_reciprocity_of_the_cross_slopes():
    mixture, f, step = model(), np.array([1.2, 3.5]), 1e-5
    up, down = np.exp(step), np.exp(-step)
    d12 = (mixture([f[0], f[1] * up])[0] - mixture([f[0], f[1] * down])[0]) / (2 * step)
    d21 = (mixture([f[0] * up, f[1]])[1] - mixture([f[0] * down, f[1]])[1]) / (2 * step)
    assert d12 == pytest.approx(d21, rel=1e-6)


def test_pure_and_henry_limits():
    mixture = model()
    assert mixture([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.9
        out = mixture(f)
        assert out[i] == pytest.approx(CAPACITY * bilayer_coverage(0.9, FIRST[i], SECOND[i]), rel=1e-13)   # eq 21
        assert out[1 - i] == 0.
        f[1 - i] = 1e-13
        assert mixture(f)[i] == pytest.approx(out[i], rel=1e-9)
    low = np.array([1e-9, 3e-9])
    np.testing.assert_allclose(mixture(low)[:2], CAPACITY * FIRST * low, rtol=1e-7)
    # Without second-layer association the model is the Langmuir equation of Markham and Benton.
    langmuir = model(second=np.zeros(2))([0.7, 2.2])[:2]
    np.testing.assert_allclose(langmuir, CAPACITY * FIRST * [0.7, 2.2] / (1. + FIRST @ [0.7, 2.2]), rtol=1e-13)
    # Saturation of the pure bilayer is two monolayers.
    assert mixture([1e9, 0.])[0] == pytest.approx(2. * CAPACITY, rel=1e-6)


def test_identical_gases_and_component_order():
    twin = model(np.array([FIRST[0], FIRST[0]]), np.array([SECOND[0], SECOND[0]]))
    shared = CAPACITY * bilayer_coverage(1.2, FIRST[0], SECOND[0])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * shared, rtol=1e-13)
    swapped = model(FIRST[::-1], SECOND[::-1])
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model()([0.6, 2.])[:2], rtol=1e-13)


def test_training_recovers_parameters():
    capacity, first, second = fit_pair(pure_pair())
    assert capacity == pytest.approx(CAPACITY, rel=1e-6)
    np.testing.assert_allclose(first, FIRST, rtol=1e-5)
    np.testing.assert_allclose(second, SECOND, rtol=1e-5)
    trained = train("Jaroniec_associates", pure_pair())
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model()([0.6, 2.])[:2], rtol=1e-6)
    assert not trained([0.6, 2.])[2]
    assert trained([0.6, 30.])[2]
    reverse = train("Jaroniec_associates", pure_pair()[::-1])
    np.testing.assert_allclose(reverse([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2], rtol=1e-6)


def test_langmuir_data_give_the_langmuir_mixture():
    # Eq 21 holds a Langmuir isotherm q_s k p / (1 + k p) in two exact forms: (N_m, K, L) = (q_s, k, 0) and
    # (q_s / 2, 2 k, k / 2). With equal q_s for the two gases both forms give the mixture of Markham and Benton.
    affinity = np.array([1.5, 0.2])
    pure = [(PRESSURES, 3.0 * k * PRESSURES / (1. + k * PRESSURES)) for k in affinity]
    for capacity, first, second in ((3.0, affinity, np.zeros(2)), (1.5, 2. * affinity, affinity / 2.)):
        np.testing.assert_allclose(capacity * bilayer_coverage(PRESSURES, first[0], second[0]), pure[0][1], rtol=1e-13)
    f = np.array([0.7, 2.2])
    expected = 3.0 * affinity * f / (1. + affinity @ f)
    np.testing.assert_allclose(model(2. * affinity, affinity / 2., 1.5)(f)[:2], expected, rtol=1e-13)
    np.testing.assert_allclose(train("Jaroniec_associates", pure)(f)[:2], expected, rtol=1e-6)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="Unknown"):
        train("Jaroniec", pure_pair())
    with pytest.raises(ValueError, match="four distinct"):
        train("Jaroniec_associates", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pure_pair()[1]])
    with pytest.raises(ValueError, match="do not identify"):
        train("Jaroniec_associates", [(PRESSURES, 0.2 * PRESSURES), (PRESSURES, 0.05 * PRESSURES)])
    with pytest.raises(ValueError, match="do not identify"):
        train("Jaroniec_associates", [(PRESSURES, 0.2 * PRESSURES), (PRESSURES, 0.05 * PRESSURES ** 1.001)])
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, -0.1])
    with pytest.raises(ValueError, match="N_m > 0"):
        AssociateBilayer(-1., FIRST, SECOND, WINDOWS)
