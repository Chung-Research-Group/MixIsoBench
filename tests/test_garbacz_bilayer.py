import numpy as np
import pytest

from mixture_isotherms.multilayer.garbacz_bilayer import GarbaczBilayer, fit_cross, train
from mixture_isotherms.multilayer.jaroniec_associates import AssociateBilayer, bilayer_coverage

PRESSURES = np.geomspace(2e-3, 20., 30)
WINDOWS = np.array([[2e-3, 20.], [2e-3, 20.]])
CAPACITY = 2.8
FIRST = np.array([1.8, 0.25])       # K_A, K_B
SECOND = np.array([0.04, 0.3])      # L_A = K_A/A = 1 / p_s,A and L_B
CLOSURE = FIRST[0] * SECOND[1] + FIRST[1] * SECOND[0]
CROSS = 3.0 * CLOSURE               # C_AB of eq 36
STATES = np.array([[0.3, 2.0], [1.0, 1.0], [2.0, 0.4], [4.0, 6.0], [0.8, 12.]])


def model(cross=CROSS, first=FIRST, second=SECOND, capacity=CAPACITY):
    return GarbaczBilayer(capacity, first, second, cross, WINDOWS)


def pure_pair(first=FIRST, second=SECOND, capacity=CAPACITY):
    return [(PRESSURES, capacity * bilayer_coverage(PRESSURES, k, l)) for k, l in zip(first, second)]


def calibration(cross=CROSS, first=FIRST, second=SECOND):
    mixture = model(cross, first, second)
    return STATES, np.array([mixture(f)[:2] for f in STATES])


def layer_count(f, first, kk, kl):
    """Molecules of each gas for each site from eqs 24 and 28 at i = 2, layer by layer.
    kk[k] = K_k/k and kl[k][l] = K_k/l (gas k on top of gas l)."""
    bare = first * f                                                 # eq 24, over v
    on_top = np.array([[(kk[k] if k == l else kl[k][l]) * f[k] * bare[l] for l in range(2)] for k in range(2)])
    vacant = 1. / (1. + bare.sum() + on_top.sum())                   # M = v + N(1)
    first_layer = bare + on_top.sum(axis=0)                          # gas l in layer 1, bare or covered
    second_layer = on_top.sum(axis=1)                                # gas k in layer 2
    return vacant * (first_layer + second_layer), vacant, vacant * on_top.sum()


def test_layer_count_of_eqs_24_and_28_and_totals_of_eqs_33_to_37():
    f = np.array([0.7, 2.2])
    kab, kba = 0.5, 0.17                                             # K_A/B and K_B/A
    count, vacant, second = layer_count(f, FIRST, SECOND, [[0., kab], [kba, 0.]])
    cross = FIRST[0] * kba + FIRST[1] * kab                          # eq 36
    mixture = model(cross)
    np.testing.assert_allclose(mixture.coverage(f), count, rtol=1e-13)
    c = FIRST * SECOND                                               # eq 35
    layers = mixture.layers(f)
    assert layers["vacant"] == pytest.approx(vacant, rel=1e-13)
    first_layer_minus_second = count.sum() - 2. * second
    assert first_layer_minus_second / vacant == pytest.approx(FIRST @ f, rel=1e-13)                       # eq 33
    assert second / vacant == pytest.approx(c @ f ** 2 + cross * f[0] * f[1], rel=1e-13)                  # eq 34
    upper = c @ f ** 2 + cross * f[0] * f[1]
    printed = (FIRST @ f + 2. * upper) / (1. + FIRST @ f + upper)                                        # eq 37
    assert mixture.coverage(f).sum() == pytest.approx(printed, rel=1e-13)
    # Only the sum C_AB enters: another split of the same sum gives the same loadings.
    other, _, _ = layer_count(f, FIRST, SECOND, [[0., cross / FIRST[1]], [0., 0.]])
    np.testing.assert_allclose(other, count, rtol=1e-13)


def test_closure_of_eq_40_is_the_jaroniec_associates_workflow():
    f = np.array([0.7, 2.2])
    closed = model(CLOSURE)
    lower, upper = FIRST @ f, SECOND @ f
    eq40 = lower * (1. + 2. * upper) / (1. + lower * (1. + upper))
    assert closed.coverage(f).sum() == pytest.approx(eq40, rel=1e-13)
    associates = AssociateBilayer(CAPACITY, FIRST, SECOND, WINDOWS)
    np.testing.assert_allclose(closed(f)[:2], associates(f)[:2], rtol=1e-13)
    assert closed.omega == pytest.approx(1., rel=1e-13)
    # Eq 39 as printed, K_k/l = K_k, gives C_AB = 2 K_A K_B. For two equal gases it does not give the pure-component isotherm.
    k, l = 1.3, 0.5
    literal = GarbaczBilayer(1., np.array([k, k]), np.array([l, l]), 2. * k * k, WINDOWS)
    closure = GarbaczBilayer(1., np.array([k, k]), np.array([l, l]), 2. * k * l, WINDOWS)
    pure = bilayer_coverage(1., k, l)
    assert closure.coverage([.5, .5]).sum() == pytest.approx(pure, rel=1e-13)
    assert abs(literal.coverage([.5, .5]).sum() - pure) > 0.1


def test_loadings_are_derivatives_of_the_site_partition_function_and_reciprocal():
    f, step = np.array([0.7, 2.2]), 1e-6
    c = FIRST * SECOND

    def log_xi(p):
        return np.log(1. + FIRST @ p + c @ p ** 2 + CROSS * p[0] * p[1])

    mixture = model()
    for i in range(2):
        up, down = f.copy(), f.copy()
        up[i] *= np.exp(step)
        down[i] *= np.exp(-step)
        assert mixture.coverage(f)[i] == pytest.approx((log_xi(up) - log_xi(down)) / (2 * step), rel=1e-8)
    f, step = np.array([1.2, 3.5]), 1e-5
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
        assert out[i] == pytest.approx(CAPACITY * bilayer_coverage(0.9, FIRST[i], SECOND[i]), rel=1e-13)   # eq 38
        assert out[1 - i] == 0.
    low = np.array([1e-9, 3e-9])
    np.testing.assert_allclose(mixture(low)[:2], CAPACITY * FIRST * low, rtol=1e-7)
    assert sum(mixture([1e6, 1e6])[:2]) == pytest.approx(2. * CAPACITY, rel=1e-5)


def test_identical_gases_and_component_order():
    k, l = np.array([FIRST[0]] * 2), np.array([SECOND[0]] * 2)
    twin = GarbaczBilayer(CAPACITY, k, l, 2. * k[0] * l[0], WINDOWS)
    shared = CAPACITY * bilayer_coverage(1.2, k[0], l[0])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * shared, rtol=1e-13)
    swapped = GarbaczBilayer(CAPACITY, FIRST[::-1], SECOND[::-1], CROSS, WINDOWS)
    np.testing.assert_allclose(swapped([2., 0.6])[:2][::-1], model()([0.6, 2.])[:2], rtol=1e-13)


def test_training_recovers_the_pure_constants_and_the_cross_constant():
    trained = train("Garbacz_bilayer", pure_pair(), calibration())
    assert trained.capacity == pytest.approx(CAPACITY, rel=1e-6)
    np.testing.assert_allclose(trained.first, FIRST, rtol=1e-5)
    np.testing.assert_allclose(trained.second, SECOND, rtol=1e-5)
    assert trained.cross == pytest.approx(CROSS, rel=1e-5)
    assert trained.omega == pytest.approx(3., rel=1e-5)
    np.testing.assert_allclose(trained([0.6, 2.])[:2], model()([0.6, 2.])[:2], rtol=1e-6)
    assert not trained([0.6, 2.])[2]
    assert trained([0.6, 30.])[2]
    f, q = calibration()
    reverse = train("Garbacz_bilayer", pure_pair()[::-1], (f[:, ::-1], q[:, ::-1]))
    np.testing.assert_allclose(reverse([2., 0.6])[:2][::-1], trained([0.6, 2.])[:2], rtol=1e-6)
    # Calibration data made with the closure of eq 40 give omega = 1.
    closed = train("Garbacz_bilayer", pure_pair(), calibration(CLOSURE))
    assert closed.omega == pytest.approx(1., rel=1e-5)
    # Calibration data without unlike stacking give C_AB near zero.
    none = train("Garbacz_bilayer", pure_pair(), calibration(0.))
    assert none.cross * WINDOWS[0, 1] * WINDOWS[1, 1] < 1e-8


def test_cross_fit_keeps_the_pure_constants():
    base = model(0.)
    fitted = fit_cross(base, calibration())
    assert fitted.capacity == base.capacity
    np.testing.assert_array_equal(fitted.first, base.first)
    np.testing.assert_array_equal(fitted.second, base.second)
    assert fitted.cross == pytest.approx(CROSS, rel=1e-8)


def test_bad_input_is_rejected():
    with pytest.raises(ValueError, match="Unknown"):
        train("Garbacz", pure_pair(), calibration())
    with pytest.raises(ValueError, match="calibration"):
        train("Garbacz_bilayer", pure_pair())
    f, q = calibration()
    with pytest.raises(ValueError, match="positive fugacities"):
        train("Garbacz_bilayer", pure_pair(), (f[:, :1], q[:, :1]))
    with pytest.raises(ValueError, match="positive fugacities"):
        train("Garbacz_bilayer", pure_pair(), (-f, q))
    with pytest.raises(ValueError, match="positive calibration loading"):
        train("Garbacz_bilayer", pure_pair(), (f, np.column_stack((q[:, 0], 0. * q[:, 1]))))
    with pytest.raises(ValueError, match="four distinct"):
        train("Garbacz_bilayer", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pure_pair()[1]], calibration())
    with pytest.raises(ValueError, match="Two pure"):
        train("Garbacz_bilayer", pure_pair()[:1], calibration())
    with pytest.raises(ValueError, match="nonnegative"):
        model()([0.2, -0.1])
    with pytest.raises(ValueError, match="C_AB >= 0"):
        model(-1.)
