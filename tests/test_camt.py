import numpy as np
import pytest

from mixture_isotherms import camt


def test_linear_unary_fit_and_langmuir_limit():
    f = np.geomspace(.01, 10, 14)
    capacity = 3.2
    ks = np.array([1.3, .5])
    pure = [(f, capacity * k * f / (1 + k * f)) for k in ks]
    model = camt.train(pure, site_capacity=capacity)
    np.testing.assert_allclose(model.affinity_bar_inv, ks)
    np.testing.assert_allclose(model.lateral, 0., atol=1e-12)
    for fs in ([0., 0.], [.02, 0.], [.6, .9], [.01, 30.]):
        act = ks * fs
        q1, q2, outside = model(fs)
        np.testing.assert_allclose([q1, q2], capacity * act / (1 + act.sum()))
        assert outside == (max(fs) > 10.)


def test_reported_mg_mof74_co2_ch4_selectivity():
    # Table 1 linear fits, with pressures converted from atm to bar.
    rt = 0.008314462618 * 298.
    k = np.exp(-np.array([-9.25, 3.89]) / rt) / 1.01325
    lateral = np.array([2.70, .46]) / rt
    f = 1.01325 * np.array([.1, .9])
    for factor, plotted in [(1., 360.), (.5, 440.)]:
        pred = camt.CAMT(1., k, lateral, ((.001, 10.),) * 2, factor)
        a, b, _ = pred(f)
        assert 9 * a / b == pytest.approx(plotted, abs=3.)  # Fig. 3, top right
        assert -rt * pred._interaction[0, 1] == pytest.approx(-1.11445 * factor, abs=.001)


def test_refuses_incompatible_site_counts_and_cooperative_branch():
    f = np.array([.1, 1.])
    pure = [(f, f)] * 2
    with pytest.raises(ValueError, match="capacity"):
        camt.train(pure, site_capacity=None)
    with pytest.raises(ValueError, match="coverages"):
        camt.train(pure, site_capacity=1.)
    with pytest.raises(ValueError, match="single-phase"):
        camt.CAMT(2., (2., 3.), (4.01, 1.), ((.01, 10.),) * 2)
