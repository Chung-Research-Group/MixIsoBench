import math

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

from mixture_isotherms.langmuir.heterogeneous import AHEL, HIAS, BinomialPure, hel_patch_average, train
from mixture_isotherms.core.models import FittedPure, predict


BOUNDS = np.array([[.001, 100.], [.001, 100.]])


def test_analytic_hel_matches_uniform_energy_integral_and_extended_langmuir():
    cap, b = np.array([3., 2.]), np.array([1.1, .4])
    f = np.array([[0, 0], [0, .8], [1, 0], [.2, .4], [5, 3]])
    nodes, weights = leggauss(32)
    for halfwidth in (0., .6, 4):
        model = AHEL(cap, b, halfwidth, BOUNDS)
        expected = hel_patch_average(f, cap, np.exp(nodes[:, None]*halfwidth)*b, weights/2)
        np.testing.assert_allclose(model.states(f)[0], expected, rtol=1e-12)
    with pytest.raises(ValueError, match="weights"):
        hel_patch_average(f, cap, [b], np.array([2.]))


def test_ahel_fit():
    model = AHEL(np.array([3., 2.]), np.array([4., .25]), 1.25, BOUNDS)
    p = np.geomspace(.002, 40., 17)
    z = np.zeros_like(p)
    data = [(p, model.states(np.column_stack(s))[0][:, i])
            for i, s in enumerate(((p, z), (z, p)))]
    fitted = train("AHEL_uniform", data)
    state = [[.3, .7], [1.4, .1]]
    np.testing.assert_allclose(fitted.states(state)[0], model.states(state)[0], rtol=1e-6)


def test_published_table_a1_and_local_ias_by_independent_solver():
    # Table A1: P_ref=1 kPa, so multiply b by 100 for fugacities in bar.
    co2 = BinomialPure(7.502, -22.3959+math.log(100), 1.3002, 19)
    propane = BinomialPure(2.225, -43.3796+math.log(100), 3.9968, 11)
    for p, target_mean, target_sd in ((co2, -6.864, 3.673), (propane, -5.824, 6.193)):
        energies, frac = p.sites()
        mean = np.dot(energies - math.log(100), frac)
        assert mean == pytest.approx(target_mean, abs=.001)
        # The propane parameters as printed give 6.19405; the table prints 6.193.
        assert np.sqrt(np.dot((energies-np.dot(energies,frac))**2, frac)) == pytest.approx(target_sd, abs=.0011)
    m = HIAS([co2, propane], BOUNDS)
    f = [.24, .1693]  # Fig. 1, total 40.93 kPa.
    expected = np.zeros(2)
    for logb, w in zip(m.log_b, m.weights):
        local = tuple(FittedPure("langmuir", (cap, np.exp(b)), .001, 100.)
                      for cap,b in zip(m.cap,logb))
        expected += w * np.array(predict("iast", local, f)[:2])
    np.testing.assert_allclose(m(f)[:2], expected, rtol=2e-10)
    np.testing.assert_allclose(HIAS([propane, co2], BOUNDS)(f[::-1])[:2][::-1], expected, rtol=2e-10)
    assert m([0, 0]) == (0., 0., False)
    assert m([0, .4])[1] == pytest.approx(propane.loading(.4))


def test_hias_pure_fit_and_equilibrium_response():
    cap = (2.2, 3.0)
    source = [BinomialPure(cap[0], -5., .55, 18), BinomialPure(cap[1], -7., .7, 15)]
    p = np.geomspace(.002, 100., 21)
    params = train("HIAS_binomial", [(p, s.loading(p)) for s in source])
    f = np.array([[0, .02], [.22, 0], [.025, .55], [1., 1.]])
    target = HIAS(source, BOUNDS)
    np.testing.assert_allclose(params.states(f)[0], target.states(f)[0], rtol=1e-5)
    m = np.array([.4, .6])
    eps = 1.e-5
    slopes = []
    for i in range(2):
        shift = np.zeros(2)
        shift[i] = eps
        plus, minus = params.states(np.array([m*np.exp(shift), m*np.exp(-shift)]))[0]
        slopes.append((plus-minus)/(2*eps))
    assert slopes[0][1] == pytest.approx(slopes[1][0], abs=1e-7)
