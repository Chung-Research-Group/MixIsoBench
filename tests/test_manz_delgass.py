import itertools
import math
from decimal import Decimal, localcontext

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms._solution import IASTModel, PureIsotherm
from mixture_isotherms.cli import catalog
from mixture_isotherms.manz_delgass import (ALPHA_BOUNDS, K_SPAN, M_MAX, ManzDelgass, SiteGroup, fit_manz_delgass,
                                            fitscore, train)

PRESSURES = np.geomspace(1e-3, 20., 30)


def direct_sum(x, alpha, k1, k2, m, n):
    """Eqs 4, 8, 10, 12 and 16 for integer m, state by state."""
    s, y = (k1 * x) ** alpha, k2 * x
    ct = (1 + y + y ** 2 + y ** 3 + y ** 4) ** 1.5                    # eq 11
    ratios = [s * y ** (j - 1) for j in range(1, m + 1)]                # [A_j S]/[S], eqs 4 and 8
    ratios.append((1 + m / (m + 1) * (ct - 1)) * s * y ** m)            # eq 10
    empty = 1 / (1 + sum(ratios))                                      # eq 12
    return n * empty * sum(j * r for j, r in enumerate(ratios, start=1))   # eq 16


def eq20_decimal(u, alpha, k1, k2, m):
    """Eq 20 with 50 digits at x = exp(u), N = 1."""
    x = u.exp()
    s, y = (k1 * x) ** alpha, k2 * x
    g = (1 - y ** (m + 1)) / (1 - y)
    b = (1 - (m + 2) * y ** (m + 1) + (m + 1) * y ** (m + 2)) / (1 - y) ** 2
    ct = (1 + y + y ** 2 + y ** 3 + y ** 4) ** Decimal("1.5")
    return s * (b + m * y ** m * (ct - 1)) / (1 + s * (g + m / (m + 1) * y ** m * (ct - 1)))


def test_eq20_equals_the_sum_over_the_states_for_integer_m():
    for m in (1, 2, 5, 12):
        for alpha, k1, k2 in ((0.7, 3.0, 0.5), (1.3, 0.02, 4.0), (1.0, 50., 1.0)):
            x = np.array([1e-6, 1e-3, 0.1, 0.5, 0.99 / k2, 1. / k2, 1.01 / k2, 2.0, 10., 1e3])
            expected = [direct_sum(v, alpha, k1, k2, m, 2.0) for v in x]
            np.testing.assert_allclose(ManzDelgass([(alpha, k1, k2, m, 2.0)]).loading(x), expected, rtol=1e-12)


def test_limits():
    f = np.geomspace(1e-4, 1e3, 29)
    sips = PureIsotherm("S", (2.0, 0.7, 0.6))
    for isotherm in (ManzDelgass([(0.6, 0.7, 3.0, 0., 2.0)]), ManzDelgass([(0.6, 0.7, 0., 4.0, 2.0)])):
        for value in f:      # m = 0 (eq 27); K2 = 0 tunes out m (section 2.7)
            np.testing.assert_allclose(isotherm.evaluate_log(math.log(value)), sips.evaluate_log(math.log(value)),
                                       rtol=1e-12)
    np.testing.assert_allclose(ManzDelgass([(1., 0.7, 3.0, 0., 2.0)]).loading(f), 2.0 * 0.7 * f / (1 + 0.7 * f),
                               rtol=1e-13)                              # eq 26
    alpha, k1, k2, m, n = 0.8, 2.0, 0.5, 3.0, 1.5
    isotherm = ManzDelgass([(alpha, k1, k2, m, n)])
    for x in (1e-9, 1e-11):                                             # eq 70
        s = (k1 * x) ** alpha
        assert isotherm.loading(x) == pytest.approx(n * s / (1 + s), rel=20 * k2 * x)
    s, ct = (k1 / k2) ** alpha, 5 ** 1.5                                # eqs 21 and 22 at K2 x = 1
    at_one = n * s * ((m + 1) * (m + 2) / 2 + m * (ct - 1)) / (1 + s * ((m + 1) + m / (m + 1) * (ct - 1)))
    assert isotherm.loading(1 / k2) == pytest.approx(at_one, rel=1e-13)
    np.testing.assert_allclose(isotherm.loading(np.array([1 - 1e-9, 1 + 1e-9]) / k2), at_one, rtol=1e-8)
    for parameters in ((alpha, k1, k2, m, n), (0.05, 1e-3, 1e-4, 50., 0.3), (5., 10., 1e3, 1e-3, 2.)):
        assert ManzDelgass([parameters]).loading(1e300) == pytest.approx((1 + parameters[3]) * parameters[4],
                                                                         rel=1e-12)   # eq 23
    for parameters in ((alpha, k1, k2, m, n), (alpha, k1, k2, 0., n)):   # x = 0 (section 2.7)
        assert ManzDelgass([parameters]).loading(0.) == 0.
        assert ManzDelgass([parameters]).evaluate_log(-math.inf) == (0., 0., 0.)
    two = ManzDelgass([(alpha, k1, k2, m, n), (1.2, 0.1, 0.02, 0., 0.7)])  # eq 42
    np.testing.assert_allclose(two.loading(f), isotherm.loading(f) + ManzDelgass([(1.2, 0.1, 0.02, 0., 0.7)]).loading(f),
                               rtol=1e-14)


def test_monotone_over_the_bounds_of_the_fit():
    rng = np.random.default_rng(5)
    span = math.log(K_SPAN)
    corners = itertools.product(ALPHA_BOUNDS, (-span, span), (-span, span), (0., 1e-9, 1., M_MAX))
    samples = [(math.exp(rng.uniform(*np.log(ALPHA_BOUNDS))), rng.uniform(-span, span), rng.uniform(-span, span),
                float(rng.choice([rng.uniform(0., 1e-3), rng.uniform(0., 3.), rng.uniform(0., M_MAX)])))
               for _ in range(300)]
    u = np.linspace(-60., 60., 6001)
    for alpha, l1, l2, m in [*corners, *samples]:
        q, slope = SiteGroup(alpha, math.exp(l1), math.exp(l2), m, 1.).values(u)
        assert np.isfinite(q).all() and np.isfinite(slope).all()
        assert (slope >= 0).all()
        assert (np.diff(q) >= -8 * np.finfo(float).eps * q[1:]).all()
        assert q[-1] <= (1 + m) * (1 + 1e-14)


def test_slope_against_differences():
    cases = [(0.8, 2.0, 0.08, 2.5, 1.5), (0.3, 1e3, 1e-3, 50., 0.4), (4.0, 0.05, 2.0, 0.2, 1.0), (1.1, 7.0, 0.3, 1e-4, 2.)]
    for parameters in cases:
        isotherm = ManzDelgass([parameters])
        for logf in np.linspace(-8., 8., 17) - math.log(parameters[2]):
            q, slope, _ = isotherm.evaluate_log(logf)
            h = 1e-4
            values = [isotherm.loading(math.exp(logf + k * h)) for k in (-2, -1, 1, 2)]
            difference = (values[0] - 8 * values[1] + 8 * values[2] - values[3]) / (12 * h)
            if slope > 1e-5 * q:
                assert slope == pytest.approx(difference, rel=1e-7)
    with localcontext() as context:       # 50 digits, noninteger m, near and away from K2 x = 1
        context.prec = 50
        for alpha, k1, k2, m, logf in ((0.55, 300., 1.2, 0.37, 0.2), (2.4, 0.3, 0.05, 7.5, 3.0004),
                                       (0.9, 3.0, 0.5, 13.25, 0.6931), (1.7, 0.02, 4e3, 0.0123, -8.0)):
            args = [Decimal(repr(v)) for v in (alpha, k1, k2, m)]
            h = Decimal("1e-20")
            u = Decimal(repr(logf))
            q = eq20_decimal(u, *args)
            slope = (eq20_decimal(u + h, *args) - eq20_decimal(u - h, *args)) / (2 * h)
            values = ManzDelgass([(alpha, k1, k2, m, 1.)]).evaluate_log(logf)
            assert values[0] == pytest.approx(float(q), rel=1e-13)
            assert values[1] == pytest.approx(float(slope), rel=1e-11)


def test_spreading_pressure_against_quadrature():
    cases = [[(0.8, 2.0, 0.08, 2.5, 1.5)], [(0.3, 1e3, 1e-3, 50., 0.4)], [(4.0, 0.05, 2.0, 0.2, 1.0)],
             [(1.0, 20.0, 1e-3, 0., 1.0), (0.7, 0.05, 0.08, 3.0, 2.0)]]
    for groups in cases:
        isotherm = ManzDelgass(groups)
        for f in (1e-6, 0.05, 1. / groups[-1][2], 3., 1e4):
            reference = 0.
            for alpha, k1, k2, m, n in groups:
                group = ManzDelgass([(alpha, k1, k2, m, n)])
                low = min(math.log(f), -math.log(k2) - 60., -math.log(k1) - 60. / alpha) - 1.
                edges = sorted({low, math.log(f), *(p for p in (-math.log(k2) - 1, -math.log(k2), -math.log(k2) + 1,
                                                               -math.log(k1)) if low < p < math.log(f))})
                reference += n / alpha * float(np.logaddexp(0., alpha * (math.log(k1) + low)))
                for a, b in zip(edges[:-1], edges[1:]):
                    reference += quad(lambda v: group.loading(math.exp(v)), a, b, epsabs=0., epsrel=1e-13, limit=500)[0]
            assert isotherm.spreading_pressure(f) == pytest.approx(reference, rel=1e-9)
    assert ManzDelgass([(0.8, 2.0, 0.08, 2.5, 1.5)]).spreading_pressure(0.) == 0.


def test_fitscore_of_eqs_48_and_49():
    # x^(1/3) = 0, 0.1, 0.2, 0.3, 0.5; weights (eqs 54 to 56) = 0.05, 0.1, 0.1, 0.15, 0.1.
    x = np.array([0.027, 0., 0.125, 0.001, 0.008])
    measured = np.array([1.0, 0., 1.44, 0.16, 0.81])
    model = np.array([1.0, 0., 1.21, 0.09, 0.64])
    score, gamma, lam = fitscore(x, measured, model)
    assert gamma == pytest.approx(0.1 * 0.01 + 0.1 * 0.01 + 0.1 * 0.01, rel=1e-12)
    assert lam == pytest.approx(0.1 * 0.16 + 0.1 * 0.81 + 0.15 * 1.0 + 0.1 * 1.44, rel=1e-12)
    assert score == pytest.approx(math.sqrt(0.391) / (math.sqrt(0.391) + math.sqrt(0.003)), rel=1e-12)
    assert fitscore(x, measured, measured)[0] == 1.


def test_fit_recovers_parameters():
    truth = (0.8, 2.0, 0.08, 2.5, 1.5)
    fitted = fit_manz_delgass(PRESSURES, ManzDelgass([truth]).loading(PRESSURES))
    np.testing.assert_allclose(fitted.parameters()[0], truth, rtol=1e-5)
    truth = [(1.0, 5.0, 2.0, 1.0, 1.0), (1.0, 0.2, 0.15, 2.0, 1.0)]
    for order in (truth, truth[::-1]):
        fitted = fit_manz_delgass(PRESSURES, ManzDelgass(order).loading(PRESSURES), groups=2)
        np.testing.assert_allclose(fitted.parameters(), truth, rtol=1e-5)    # group 1 has the larger K1
    # The data cannot identify m and K2 of Langmuir data or of a straight line; the isotherm stays valid.
    for loading in (3.0 * 0.5 * PRESSURES / (1 + 0.5 * PRESSURES), 0.3 * PRESSURES):
        fitted = fit_manz_delgass(PRESSURES, loading)
        assert fitscore(PRESSURES, loading, fitted.loading(PRESSURES))[0] > 0.9999
        slope = fitted.slope(np.geomspace(1e-8, 1e8, 401))
        assert np.isfinite(slope).all() and (slope >= 0).all()


def test_zero_m_is_iast_of_sips_isotherms():
    md = [ManzDelgass([(0.8, 2.0, 0.3, 0., 1.5)]), ManzDelgass([(1.2, 0.4, 7.0, 0., 2.5)])]
    sips = [PureIsotherm("S", (1.5, 2.0, 0.8)), PureIsotherm("S", (2.5, 0.4, 1.2))]
    for state in ([0.3, 0.7], [2., 0.01], [1e-4, 5.]):
        np.testing.assert_allclose(IASTModel(md).state(state)["n"], IASTModel(sips).state(state)["n"], rtol=1e-10)
    pure = [(PRESSURES, np.array([gas.loading(f) for f in PRESSURES])) for gas in sips]
    predict = train("IAST_MD", pure)
    for state in ([0.3, 0.7], [2., 0.01]):
        np.testing.assert_allclose(predict(state)[:2], IASTModel(sips).state(state)["n"], rtol=1e-5)


def test_mixture_pure_limit_and_order_of_the_gases():
    gases = [ManzDelgass([(0.8, 2.0, 0.08, 2.5, 1.5)]), ManzDelgass([(1.1, 0.3, 0.05, 1.0, 2.0)])]
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in gases]
    predict = train("IAST_MD", pure)
    state = np.array([0.6, 1.9])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), IASTModel(gases).state(state)["n"], rtol=1e-5)
    assert not outside
    assert predict([30., 30.])[2]
    single = predict([0.5, 0.])
    assert single[0] == pytest.approx(gases[0].loading(0.5), rel=1e-5) and single[1] == 0.
    np.testing.assert_allclose(train("IAST_MD", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-10)
    same = train("IAST_MD", [pure[0], pure[0]])
    np.testing.assert_allclose(same([0.3, 0.9])[:2], np.array([0.25, 0.75]) * gases[0].loading(1.2), rtol=1e-5)
    rows = catalog()
    assert (rows["IAST_MD"]["row"], rows["IAST_MD2"]["row"]) == ("98", "99")
    assert rows["IAST_MD2"]["pure_input"] == "Manz–Delgass (MD)"


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="5 distinct"):
        fit_manz_delgass([1., 2., 3., 4.], [.3, .5, .6, .7])
    with pytest.raises(ValueError, match="10 distinct"):
        fit_manz_delgass(PRESSURES[:9], PRESSURES[:9], groups=2)
    with pytest.raises(ValueError, match="zero loading at zero"):
        fit_manz_delgass([0., 1., 2., 3., 4., 5.], [.1, .3, .5, .6, .7, .8])
    with pytest.raises(ValueError, match="nonnegative"):
        fit_manz_delgass(PRESSURES, -PRESSURES)
    with pytest.raises(ValueError, match="one or two"):
        fit_manz_delgass(PRESSURES, PRESSURES, groups=3)
    for parameters in ((0., 1., 1., 1., 1.), (1., 0., 1., 1., 1.), (1., 1., -1., 1., 1.), (1., 1., 1., -1., 1.),
                       (1., 1., 1., math.inf, 1.), (1., 1., 1., 1., 0.)):
        with pytest.raises(ValueError, match="alpha > 0"):
            SiteGroup(*parameters)
    with pytest.raises(ValueError, match="nonnegative"):
        ManzDelgass([(1., 1., 1., 1., 1.)]).loading(-1.)
    with pytest.raises(ValueError, match="eq 46"):
        fitscore([0., 1.], [0., -1.], [0., 1.])
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    with pytest.raises(ValueError, match="Two pure"):
        train("IAST_MD", [(PRESSURES, PRESSURES)])
