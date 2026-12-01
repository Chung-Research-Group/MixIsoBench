import math

import numpy as np
import pytest
from scipy.integrate import dblquad, quad
from scipy.special import ndtri

from mixture_isotherms.langmuir.jaroniec_rudzinski import (GaussianLangmuirMixture, fit_correlation, fit_pure,
                                                           gaussian_langmuir, mixture_coverage, train)

PRESSURES = np.geomspace(1e-3, 10., 30)
WIDE = np.array([[1e-12, 1e12], [1e-12, 1e12]])
CAPACITY, AFFINITY, WIDTH = 3., (math.log(2.), math.log(.3)), (2.5, 1.2)


def model(rho, width=WIDTH, affinity=AFFINITY):
    return GaussianLangmuirMixture(CAPACITY, affinity, width, rho, WIDE)


def test_total_coverage_is_equation_11_as_printed():
    # Energies in units of kT with K_i = 1: b_i = exp(e_i). Covariance matrix A of eq 8.
    ebar, gamma, rho = np.array(AFFINITY), np.array(WIDTH), .7
    a11, a22 = gamma ** 2
    a12 = a21 = rho * gamma[0] * gamma[1]
    det = a11 * a22 - a12 * a21
    p = (.4, 1.5)

    def integrand(e2, e1):
        b1p1, b2p2 = math.exp(e1) * p[0], math.exp(e2) * p[1]
        d1, d2 = e1 - ebar[0], e2 - ebar[1]
        density = math.exp((a22 * d1 ** 2 - (a12 + a21) * d1 * d2 + a11 * d2 ** 2) / (-2. * det))
        return (b1p1 + b2p2) / (1. + b1p1 + b2p2) * density / (2. * math.pi * math.sqrt(det))

    span = 9.
    total = dblquad(integrand, ebar[0] - span * gamma[0], ebar[0] + span * gamma[0],
                    ebar[1] - span * gamma[1], ebar[1] + span * gamma[1], epsabs=1e-11, epsrel=1e-10)[0]
    assert mixture_coverage(p, AFFINITY, WIDTH, rho).sum() == pytest.approx(total, rel=1e-8)


def test_pure_isotherm_against_quadrature():
    for p in (1e-3, .5, 40.):
        value = quad(lambda u: math.exp(-.5 * u * u) / math.sqrt(2 * math.pi) / (1. + math.exp(-(AFFINITY[0]
                     + WIDTH[0] * u)) / p), -12., 12., epsabs=1e-13, epsrel=1e-12, limit=200)[0]
        assert gaussian_langmuir(p, AFFINITY[0], WIDTH[0])[0] == pytest.approx(value, rel=1e-9)


def test_henry_limit_is_equation_23_for_any_correlation():
    for rho in (-.5, 0., .95, 1.):
        mixture = model(rho)
        q1, q2, _ = mixture([1e-12, 3e-12])
        assert (q1 / 1e-12, q2 / 3e-12) == pytest.approx(tuple(mixture.henry()), rel=1e-6)
        assert mixture.henry()[0] == pytest.approx(CAPACITY * 2. * math.exp(2.5 ** 2 / 2.), rel=1e-12)


def test_rho_one_is_the_matched_energy_integral_and_rho_zero_the_product():
    p = np.array([.6, 2.])

    def matched(f):
        z = ndtri(f)
        terms = np.exp(np.array(AFFINITY) + np.array(WIDTH) * z) * p
        return terms / (1. + terms.sum())

    expected = [quad(lambda f: matched(f)[i], 0., 1., epsabs=1e-13, epsrel=1e-11, limit=400)[0] for i in range(2)]
    np.testing.assert_allclose(mixture_coverage(p, AFFINITY, WIDTH, 1.), expected, rtol=1e-8)
    np.testing.assert_allclose(mixture_coverage(p, AFFINITY, WIDTH, .999999), expected, rtol=1e-5)

    def independent(u2, u1):
        terms = np.exp(np.array(AFFINITY) + np.array(WIDTH) * [u1, u2]) * p
        return terms[0] / (1. + terms.sum()) * math.exp(-.5 * (u1 * u1 + u2 * u2)) / (2 * math.pi)

    value = dblquad(independent, -9., 9., -9., 9., epsabs=1e-11, epsrel=1e-10)[0]
    assert mixture_coverage(p, AFFINITY, WIDTH, 0.)[0] == pytest.approx(value, rel=1e-8)


def test_pure_limits_and_continuity():
    mixture = model(.6)
    for p in (.01, 1., 30.):
        assert mixture([p, 0.])[:2] == pytest.approx((mixture.pure(0, p)[0], 0.), rel=1e-12)
        assert mixture([0., p])[:2] == pytest.approx((0., mixture.pure(1, p)[0]), rel=1e-12)
        q1, q2, _ = mixture([p, 1e-12])
        assert q1 == pytest.approx(mixture.pure(0, p)[0], rel=1e-8) and 0. < q2 < 1e-9


def test_identical_gases_with_full_correlation():
    gas = GaussianLangmuirMixture(CAPACITY, (AFFINITY[0], AFFINITY[0]), (WIDTH[0], WIDTH[0]), 1., WIDE)
    for p in ((.2, .7), (4., 4.)):
        total = gas.pure(0, sum(p))[0]
        assert gas(p)[:2] == pytest.approx((total * p[0] / sum(p), total * p[1] / sum(p)), rel=1e-10)


def test_component_order():
    forward = model(.4)
    backward = GaussianLangmuirMixture(CAPACITY, AFFINITY[::-1], WIDTH[::-1], .4, WIDE)
    for p in ((.3, 2.), (5., .4)):
        assert forward(p)[:2] == pytest.approx(backward(p[::-1])[:2][::-1], rel=1e-12)


def test_reciprocal_loadings():
    for rho in (0., .7, 1.):
        mixture = model(rho)

        def loading(log_p):
            return np.array(mixture(np.exp(log_p))[:2])

        base, step = np.log([.8, 1.5]), 1e-5
        dq1 = (loading(base + [0., step]) - loading(base - [0., step]))[0] / (2 * step)
        dq2 = (loading(base + [step, 0.]) - loading(base - [step, 0.]))[1] / (2 * step)
        assert dq1 == pytest.approx(dq2, rel=1e-6)


def test_fit_recovers_pure_parameters_and_correlation():
    truth = model(.6)
    pure = [(PRESSURES, truth.pure(i, PRESSURES)) for i in range(2)]
    capacity, affinity, width = fit_pure(pure)
    np.testing.assert_allclose((capacity, *affinity, *width), (CAPACITY, *AFFINITY, *WIDTH), rtol=1e-6)
    f = np.array([[.1, .5], [.5, .5], [2., .3], [1., 4.]])
    q = np.array([truth(state)[:2] for state in f])
    predict = train("JR_Gaussian_rho", pure, (f, q))
    assert predict.model.correlation == pytest.approx(.6, abs=1e-5)
    for state in ((.3, .9), (3., .1)):
        assert predict(state)[:2] == pytest.approx(truth(state)[:2], rel=1e-5)
    assert predict([20., 1.])[2] and not predict([1., 1.])[2]


def test_correlation_without_effect_is_zero():
    flat = GaussianLangmuirMixture(CAPACITY, AFFINITY, (WIDTH[0], 0.), .8, WIDE)
    f = np.array([[.1, .5], [2., .3]])
    q = np.array([flat(state)[:2] for state in f])
    assert fit_correlation(CAPACITY, AFFINITY, (WIDTH[0], 0.), WIDE, (f, q)).correlation == 0.


def test_bad_input():
    truth = model(.6)
    pure = [(PRESSURES, truth.pure(i, PRESSURES)) for i in range(2)]
    f, q = np.array([[.1, .5]]), np.array([truth([.1, .5])[:2]])
    with pytest.raises(ValueError):
        train("JR_unknown", pure, (f, q))
    with pytest.raises(ValueError):
        train("JR_Gaussian_rho", pure)
    with pytest.raises(ValueError):
        train("JR_Gaussian_rho", pure[:1], (f, q))
    with pytest.raises(ValueError):
        train("JR_Gaussian_rho", pure, (np.array([[0., .5]]), q))
    with pytest.raises(ValueError):
        fit_pure([([.1, .2, .3], [1., 1.2, 1.3])] * 2)
    with pytest.raises(ValueError):
        GaussianLangmuirMixture(CAPACITY, AFFINITY, WIDTH, 1.5, WIDE)
    for bad in ([-1., 1.], [np.nan, 1.], [1., 2., 3.]):
        with pytest.raises(ValueError):
            truth(bad)
