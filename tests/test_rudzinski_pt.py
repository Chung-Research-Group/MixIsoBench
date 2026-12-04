import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from mixture_isotherms.adsorbed_solution.rudzinski_pt import (DubininAstakhov, PotentialTheory, coalescence_constants,
                                                              fit_dubinin_astakhov, train)

PRESSURES = np.geomspace(1e-3, 8., 30)
WIDE = np.array([[1e-12, 1e12], [1e-12, 1e12]])
# Table 3 of the paper: methane and ethane on BPL at 301.4 K, p' in psia, M in mmol/g, kT/E and r.
TABLE_3_FREE = (DubininAstakhov(5.36, 1242., .38, 1.51), DubininAstakhov(11.33, 732., .217, 2.06))
TABLE_3_SATURATION = (DubininAstakhov(5.51, 1477., .349, 1.66), DubininAstakhov(10.94, 422., .242, 1.876))


def model(gases):
    return PotentialTheory(tuple(gases), WIDE)


def adsorbed_fraction(beta, c, p1, p2):
    """Eq 125 solved for X_1."""
    return brentq(lambda x: math.log(p1 / x) - beta * math.log(p2 / (1 - x)) - c, 1e-14, 1 - 1e-14, xtol=1e-15)


def test_table_4_constants_from_table_3():
    # Eq 100 with the fits at p' = p_s (values in parentheses), and eq 111 with the free fits.
    beta, c = coalescence_constants(*TABLE_3_SATURATION)
    assert beta == pytest.approx(.69, abs=.005)
    assert c == pytest.approx(3.10, abs=.01)
    beta, c = coalescence_constants(*TABLE_3_FREE)
    assert beta == pytest.approx(.57, abs=.005)
    # The table prints 3.37; Table 3 gives 3.358. The difference is in the rounding of the printed constants.
    assert c == pytest.approx(3.37, abs=.015)


def test_figure_5_adsorbed_fraction_of_methane():
    # Y_1 = 0.267, pressures in psia. Values read from the three lines of Figure 5 at 90 and 300 psia.
    readings = {(.69, 3.10): (.060, .082), (.57, 3.37): (.074, .118), (.85, 3.11): (.030, .036)}
    for (beta, c), expected in readings.items():
        for total, value in zip((90., 300.), expected):
            assert adsorbed_fraction(beta, c, .267 * total, .733 * total) == pytest.approx(value, abs=.004)


def test_mixture_satisfies_equations_111_and_22_term_by_term():
    gases = TABLE_3_FREE
    beta, c = coalescence_constants(*gases)
    mixture = model(gases)
    for p in ((20., 60.), (80., 220.), (300., 10.)):
        state = mixture.state(p)
        x1, x2 = state["X"]
        assert x1 + x2 == pytest.approx(1., abs=1e-14)
        assert math.log(p[0] / x1) - beta * math.log(p[1] / x2) == pytest.approx(c, abs=1e-11)
        assert x1 == pytest.approx(adsorbed_fraction(beta, c, *p), rel=1e-10)
        reference = [gas.loading(p0) for gas, p0 in zip(gases, state["P0"])]
        total = 1. / (x1 / reference[0] + x2 / reference[1])
        np.testing.assert_allclose(state["n"], [x1 * total, x2 * total], rtol=1e-12)
        q1, q2, _ = mixture(p)
        assert (q1, q2) == pytest.approx(tuple(state["n"]), rel=1e-14)


def test_pure_limits_and_continuity():
    gases = TABLE_3_FREE
    mixture = model(gases)
    for p in (5., 100., 900.):
        assert mixture([p, 0.])[:2] == pytest.approx((gases[0].loading(p), 0.), rel=1e-12)
        assert mixture([0., p])[:2] == pytest.approx((0., gases[1].loading(p)), rel=1e-12)
        q1, q2, _ = mixture([p, 1e-9])
        assert q1 == pytest.approx(gases[0].loading(p), rel=1e-6) and 0. < q2 < 1e-5
    assert mixture([0., 0.])[:2] == (0., 0.)


def test_identical_gases_share_the_pure_loading_at_the_total_fugacity():
    gas = DubininAstakhov(3., 40., .3, 1.7)
    mixture = model((gas, gas))
    for p in ((.3, 2.), (5., 5.), (12., .01)):
        q1, q2, _ = mixture(p)
        total = gas.loading(sum(p))
        assert q1 == pytest.approx(total * p[0] / sum(p), rel=1e-12)
        assert q2 == pytest.approx(total * p[1] / sum(p), rel=1e-12)


def test_component_order():
    forward, backward = model(TABLE_3_FREE), model(TABLE_3_FREE[::-1])
    for p in ((20., 60.), (300., 10.)):
        a, b = forward(p)[:2], backward(p[::-1])[:2]
        assert a == pytest.approx(b[::-1], rel=1e-12)


def _iast_loadings(gases, p):
    """Ideal adsorbed solution of two Dubinin-Astakhov gases by quadrature of the spreading pressure."""
    def spreading(gas, p0):
        upper = math.log(min(p0, gas.limit))
        value = quad(lambda v: gas.loading(math.exp(v)), -80., upper, epsabs=1e-13, epsrel=1e-12, limit=500)[0]
        return value + gas.capacity * max(math.log(p0 / gas.limit), 0.)

    def mismatch(x):
        return spreading(gases[0], p[0] / x) - spreading(gases[1], p[1] / (1 - x))

    x = brentq(mismatch, 1e-9, 1 - 1e-9, xtol=1e-14)
    reference = [gases[0].loading(p[0] / x), gases[1].loading(p[1] / (1 - x))]
    total = 1. / (x / reference[0] + (1 - x) / reference[1])
    return np.array([x * total, (1 - x) * total])


def test_equal_to_the_ideal_adsorbed_solution_when_the_pure_curves_coalesce():
    # r_1 = r_2 and M_1 E_1 = M_2 E_2: the condition of eqs 120 to 124 holds exactly.
    gases = (DubininAstakhov(2., 50., .4, 1.8), DubininAstakhov(4., 9., .8, 1.8))
    mixture = model(gases)
    for p in ((.5, 1.5), (3., .2), (8., 6.)):
        np.testing.assert_allclose(mixture(p)[:2], _iast_loadings(gases, p), rtol=1e-8)


def _cross_derivatives(mixture, p, step=1e-5):
    def loading(log_p):
        return np.array(mixture(np.exp(log_p))[:2])

    base = np.log(np.asarray(p, dtype=float))
    dq1 = (loading(base + [0., step]) - loading(base - [0., step]))[0] / (2 * step)
    dq2 = (loading(base + [step, 0.]) - loading(base - [step, 0.]))[1] / (2 * step)
    return dq1, dq2


def test_reciprocal_loadings_only_for_coalescing_curves():
    coalescing = model((DubininAstakhov(2., 50., .4, 1.8), DubininAstakhov(4., 9., .8, 1.8)))
    dq1, dq2 = _cross_derivatives(coalescing, (2., 3.))
    assert dq1 == pytest.approx(dq2, rel=1e-6)
    # With the free fits of Table 3 the paper's mixture rule is not reciprocal.
    dq1, dq2 = _cross_derivatives(model(TABLE_3_FREE), (60., 150.))
    assert abs(dq1 - dq2) > .05 * abs(dq2)


def test_fit_recovers_generated_parameters():
    truth = DubininAstakhov(2.5, 30., .45, 2.2)
    fitted = fit_dubinin_astakhov(PRESSURES, truth.loading(PRESSURES))
    np.testing.assert_allclose((fitted.capacity, fitted.limit, fitted.slope, fitted.exponent),
                               (2.5, 30., .45, 2.2), rtol=1e-5)


def test_train_fits_both_gases_and_flags_reference_fugacities():
    gases = (DubininAstakhov(2.5, 30., .45, 2.2), DubininAstakhov(1.8, 60., .7, 1.6))
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in gases]
    predict = train("PT_DA", pure)
    reference = PotentialTheory(gases, np.array([[PRESSURES[0], PRESSURES[-1]]] * 2))
    for p in ((.2, .5), (2., 1.)):
        q1, q2, outside = predict(p)
        assert (q1, q2) == pytest.approx(reference(p)[:2], rel=1e-5)
        assert outside == reference(p)[2]
    assert not predict([1., 1.])[2]
    assert predict([7.9, 1e-4])[2]          # p0 of gas 2 is far below its pure-component data


def test_bad_input():
    pure = [(PRESSURES, DubininAstakhov(2., 30., .4, 2.).loading(PRESSURES))] * 2
    with pytest.raises(ValueError):
        train("PT_unknown", pure)
    with pytest.raises(ValueError):
        train("PT_DA", pure[:1])
    with pytest.raises(ValueError):
        fit_dubinin_astakhov([.1, .2, .3], [1., 1.2, 1.3])
    with pytest.raises(ValueError):
        fit_dubinin_astakhov([-.1, .2, .3, .4], [1., 1.2, 1.3, 1.4])
    with pytest.raises(ValueError):
        DubininAstakhov(1., 10., -.2, 2.)
    predict = train("PT_DA", pure)
    for bad in ([-1., 1.], [np.nan, 1.], [1., 2., 3.]):
        with pytest.raises(ValueError):
            predict(bad)
