import numpy as np
import pytest

from mixture_isotherms.lattice import camt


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
    am = camt.CAMT(1., k, lateral, ((.001, 10.),) * 2, mixing="arithmetic")
    assert -rt * am._interaction[0, 1] == pytest.approx(-1.58)  # Table 2, kJ/mol
    theta = np.array(am(f)[:2])
    # Independent Eq. 6, including the vacancy fraction and arithmetic cross interaction.
    expected_k = theta / ((1 - theta.sum()) * f) * np.exp(-am._interaction @ theta)
    np.testing.assert_allclose(expected_k, k)


def test_arithmetic_geometric_controls_share_the_unary_fit():
    from mixture_isotherms.adsorbed_solution.literature import train

    theta = np.linspace(.05, .8, 10)
    for lateral in ((.4, .4), (.1, 1.4)):
        pure = [(theta / ((1-theta)*k*np.exp(l*theta)), 2*theta)
                for k, l in zip((.7, 1.1), lateral)]
        gm = train("CAMT_GM", pure, site_capacity=2.)
        am = train("CAMT_AM", pure, site_capacity=2.)
        for f in ([.3, 0], [0, .4]):
            np.testing.assert_allclose(am(f)[:2], gm(f)[:2])
        match = np.allclose(am([.3, .4])[:2], gm([.3, .4])[:2], atol=1e-6)
        assert match == (lateral[0] == lateral[1])
    pure[0] = (theta / ((1-theta)*.7*np.exp(-.5*theta)), 2*theta)
    assert train("CAMT_AM", pure, site_capacity=2.).lateral[0] == pytest.approx(-.5)
    with pytest.raises(ValueError, match="repulsion"):
        train("CAMT_GM", pure, site_capacity=2.)


def test_refuses_incompatible_site_counts_and_cooperative_branch():
    f = np.array([.1, 1.])
    pure = [(f, f)] * 2
    with pytest.raises(ValueError, match="capacity"):
        camt.train(pure, site_capacity=None)
    with pytest.raises(ValueError, match="coverages"):
        camt.train(pure, site_capacity=1.)
    with pytest.raises(ValueError, match="single-phase"):
        camt.CAMT(2., (2., 3.), (4.01, 1.), ((.01, 10.),) * 2)
