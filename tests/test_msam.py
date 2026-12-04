import numpy as np
import pytest
from numpy.testing import assert_allclose

from mixture_isotherms.adsorbed_solution.msam import MSAMModel, MSAMPure, MSAMTemperatureLaw


# CH4 and C2H6 on BPL carbon. The 1997 figure captions print negative
# prefactors and positive energies. Positive prefactors and negative signed
# adsorption energies in Eqs. 17–18 reproduce the pure-component curves in Figs. 3–4.
CH4 = MSAMTemperatureLaw(.00282103, -14578, .01276325, -1830.7, 53.63455, -.110767, .0429604)
C2H6 = MSAMTemperatureLaw(.00007960, -32871, .00069753, -22609, 14.7145, -.027962, .0094424)
TEMPERATURES = [308.15, 333.15, 373.15]


@pytest.mark.parametrize("law,expected", [
    (CH4, [[2.10, 3.35], [1.57, 2.71], [1.00, 1.90]]),
    (C2H6, [[5.30, 6.01], [4.26, 5.14], [2.83, 3.80]]),
])
def test_published_pure_curves(law, expected):
    predictions = [law.at(t).loading([5., 15.], .2) for t in TEMPERATURES]
    assert_allclose(predictions, expected, rtol=0, atol=.05)  # mol/kg, read from drawn curves


@pytest.mark.parametrize("y_ethane,expected", [
    (.52, [[6.60, 3.90], [5.78, 3.68], [4.49, 3.14]]),
    (.25, [[8.00, 4.90], [6.70, 4.35], [4.92, 3.44]]),
])
def test_published_binary_selectivities(y_ethane, expected):
    # Solid predictions in Figs. 5–6, read independently at 5 and 15 bar.
    # Tolerance reflects reading a plotted curve, not experimental uncertainty.
    gas = np.array([1 - y_ethane, y_ethane])
    for t, pair in zip(TEMPERATURES, expected):
        model = MSAMModel([CH4.at(t), C2H6.at(t)], wall_fraction=.2)
        selectivity = []
        for pressure in [5., 15.]:
            n = model.predict(pressure * gas)
            selectivity.append((n[1] / n[0]) * (gas[0] / gas[1]))
        assert_allclose(selectivity, pair, rtol=0, atol=.06)


def test_vacuum_pure_and_single_space_limits():
    pure = [MSAMPure(1.5, .9, 4., 0.), MSAMPure(6., 3.2, 4., 0.)]
    model = MSAMModel(pure, wall_fraction=.3)
    assert_allclose(model([0., 0.]), [0., 0.])
    assert_allclose(model([0., 3.]), [0., pure[1].loading(3., .3)])
    assert_allclose(model.state([3., 0.])["P0_far"], [3., np.nan], equal_nan=True)
    # R=1 and equal capacities with κ=0 collapses exactly to extended Langmuir.
    p = np.array([1.6, 3.9])
    k = np.array([1.5, 6.])
    state = MSAMModel(pure, wall_fraction=1.).state(p)
    assert_allclose(state["n"], k * p / (1 + np.sum(k * p) / 4.))
    assert np.isnan(state["P0_far"]).all()


def test_identical_components_and_henry_limit():
    pure = MSAMPure(2.1, 3.6, 4.5, .008)
    p = np.array([.7, 3.2])
    identical = MSAMModel([pure, pure], wall_fraction=.3)
    state = identical.state(p)
    assert_allclose(state["n"], pure.loading(p.sum(), .3) * p / p.sum())
    for key in ("P0_far", "P0_near"):
        assert_allclose(state[key], [p.sum(), p.sum()])
    pure2 = MSAMPure(5.1, 7.9, 2.2, .01)
    diluted = 1e-12 * p
    model = MSAMModel([pure, pure2], wall_fraction=.3)
    assert_allclose(model(diluted) / diluted, [2.1, 5.1], atol=1e-9)
    swapped = MSAMModel([pure2, pure], wall_fraction=.3)
    assert_allclose(model(p), swapped(p[::-1])[::-1], rtol=1e-7)


def test_invalid_parameters_and_domain():
    with pytest.raises(ValueError):
        CH4.at(600.)  # fitted capacity crosses zero
    with pytest.raises(ValueError):
        CH4.at(0.)
    with pytest.raises(ValueError):
        MSAMPure(1., -1., 4., .01)
    with pytest.raises(ValueError):
        MSAMModel([CH4.at(310.), C2H6.at(310.)], wall_fraction=0.)
    with pytest.raises(ValueError):
        CH4.at(310.).loading([1., np.nan], .2)
    with pytest.raises(ValueError):
        MSAMModel([CH4.at(310.), C2H6.at(310.)], .2).predict([-.1, 1.])
