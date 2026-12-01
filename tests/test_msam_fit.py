import numpy as np
import pytest

from mixture_isotherms.adsorbed_solution.msam import MSAMModel, MSAMPure
from mixture_isotherms.adsorbed_solution.msam_fit import fit_pure, train


@pytest.mark.parametrize("kappa", [0., 0.003])
def test_fixed_temperature_recovery(kappa):
    r = 0.35
    f = np.r_[0., np.geomspace(0.005, 60., 26), 3., 3.]
    truth = MSAMPure(2.4, 0.2, 4.5, kappa)
    fit = fit_pure((f, truth.loading(f, r)), r)
    np.testing.assert_allclose(
        [fit.henry_near, fit.henry_far, fit.capacity, fit.compressibility],
        [truth.henry_near, truth.henry_far, truth.capacity, kappa],
        rtol=1e-6, atol=1e-12,
    )
    if kappa == 0:
        assert fit.compressibility == 0.


def test_reference_pressure_support_and_pure_limits():
    r = 0.35
    pressures = np.geomspace(0.005, 10., 23)
    gas = MSAMPure(2.4, 0.2, 4.5, 0.003)
    series = (pressures, gas.loading(pressures, r))
    estimate = train("MSAM_Jensen", [series, series], model_inputs={"wall_fraction": r})
    assert estimate([0., 0.]) == (0., 0., False)
    q, q_inactive, outside = estimate([pressures[-1], 0.])
    assert q == pytest.approx(series[1][-1], rel=1e-6)
    assert q_inactive == 0. and not outside
    assert estimate([0.001, 0.])[2]
    assert not estimate([3., 3.])[2]
    result = estimate([7., 7.])
    assert result[2]  # Both virtual-component fugacities reach 14 bar.
    np.testing.assert_allclose(result[:2], MSAMModel([gas, gas], r).predict([7., 7.]), rtol=1e-6)


def test_single_space_omits_the_inactive_parameter():
    f = np.geomspace(0.001, 30., 20)
    truth = MSAMPure(1.7, 94., 5.2, 0.004)
    fit = fit_pure((f, truth.loading(f, 1.)), 1.)
    np.testing.assert_allclose([fit.henry_near, fit.capacity, fit.compressibility],
                               [1.7, 5.2, 0.004], rtol=1e-5)


def test_compression_can_put_capacity_below_largest_loading():
    f = np.geomspace(0.004, 60., 30)
    truth = MSAMPure(0.54, 0.14, 2.1, 0.032)
    q = truth.loading(f, 0.58)
    assert q[-1] > 3 * truth.capacity
    fit = fit_pure((f, q), 0.58)
    np.testing.assert_allclose([fit.henry_far, fit.capacity, fit.compressibility],
                               [0.14, 2.1, 0.032], rtol=1e-6)


def test_does_not_infer_wall_fraction_or_fit_unresolved_curves():
    f = np.arange(1., 8.)
    for inputs in [{}, {"wall_fraction": 0.}, {"wall_fraction": 2.},
                   {"wall_fraction": True}, {"wall_fraction": 1j}, {"wall_fraction": np.nan}]:
        with pytest.raises(ValueError, match="wall_fraction"):
            train("MSAM_Jensen", [(f, f)] * 2, model_inputs=inputs)
    with pytest.raises(ValueError, match="linear"):
        fit_pure((f, f * 3.), 0.5)
    with pytest.raises(ValueError, match="distinct positive fugacities"):
        fit_pure(([0., 1., 2., 3., 3.], [0., 0.5, 0.9, 1.1, 1.1]), 0.5)
