import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erf

from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.adsorbed_solution.dubinin_mixture import DubininAstakhov, fit_dubinin, independent_coadsorption, train

PRESSURES = np.geomspace(1e-3, 20., 30)
GASES = [DubininAstakhov(4.0, 30.0, 2.5, 2.0), DubininAstakhov(3.0, 80.0, 1.6, 1.5)]
R, T = 8.314, 293.15


def thesis_isotherm(w0_m3_kg, energy_j_mol, molar_volume_m3_mol, saturation_pa, exponent=2.0):
    """Eq 12 with q0 = W0 / V_m in mol/kg and f_s in bar."""
    return DubininAstakhov(w0_m3_kg / molar_volume_m3_mol, saturation_pa * 1e-5, energy_j_mol / (R * T), exponent)


def test_closed_forms_agree_with_quadrature_and_differences():
    for exponent in (1.0, 1.47, 2.0, 2.9, 7.0):
        isotherm = DubininAstakhov(3.0, 5.0, 2.0, exponent)
        for fugacity in (1e-4, 0.05, 2.0, 4.99, 5.0, 40.0):
            loading, slope, potential = isotherm.evaluate_log(math.log(fugacity))
            lowest = math.log(5.0) - 2.0 * 60. ** (1. / exponent)
            integral = quad(lambda v: isotherm.loading(math.exp(v)), lowest, math.log(fugacity),
                            points=[math.log(5.0)] if fugacity > 5.0 else None,
                            epsabs=1e-13, epsrel=1e-11, limit=400)[0]
            assert loading == pytest.approx(isotherm.loading(fugacity), rel=1e-13)
            assert potential == pytest.approx(integral, rel=1e-8)
            if abs(fugacity - 5.0) > 0.02:
                step = 1e-6
                difference = (isotherm.loading(fugacity * math.exp(step))
                              - isotherm.loading(fugacity * math.exp(-step))) / (2 * step)
                assert slope == pytest.approx(difference, rel=1e-6, abs=1e-12)


def test_eq44_is_the_n2_case_of_eq46():
    isotherm = DubininAstakhov(3.0, 5.0, 2.0, 2.0)
    for fugacity in (1e-3, 0.3, 4.0):
        y = math.log(5.0 / fugacity) / 2.0
        expected = 3.0 * 2.0 * math.sqrt(math.pi) / 2. * (1. - erf(y))
        assert isotherm.spreading_pressure(fugacity) == pytest.approx(expected, rel=1e-12)


def test_no_henry_law_but_a_finite_spreading_pressure():
    isotherm = DubininAstakhov(3.0, 5.0, 2.0, 1.5)
    ratios = [isotherm.loading(f) / f for f in (1e-6, 1e-9, 1e-12)]
    assert ratios[0] > ratios[1] > ratios[2]
    assert isotherm.loading(1e-30) / 1e-30 < 1e-3
    assert 0. < isotherm.spreading_pressure(1e-12) < isotherm.spreading_pressure(1e-6) < 1e-3
    assert isotherm.spreading_pressure(0.) == 0. and isotherm.evaluate_log(-math.inf) == (0., 0., 0.)
    assert isotherm.loading(50.) == 3.0


def test_mpd_reproduces_thesis_tables_5_and_6():
    """1,2-dichloroethane (A) + benzene (B) on carbon U-02 at 293.15 K: Tables 3, 5, 6 and 17."""
    dcle = thesis_isotherm(0.482e-3, 0.912 * 15.59e3, 78.92e-6, 8339.)
    benzene = thesis_isotherm(0.448e-3, 1.000 * 17.00e3, 88.97e-6, 9985.)
    model = IASTModel([dcle, benzene])
    # p(A) Pa, p(B) Pa, calculated x(C6H6) and N_tot (mol/kg) of Table 6.
    rows = [(44.88, 1.15, .053, 2.755), (196.28, 7.23, .057, 4.046), (21.35, 1.38, .139, 2.198),
            (325.54, 37.65, .144, 4.484), (91.48, 14.14, .221, 3.428), (848.10, 222.38, .234, 5.169),
            (2.97, .51, .375, 1.103), (179.18, 64.20, .356, 4.056), (.96, .31, .566, .750),
            (249.60, 158.70, .469, 4.372), (1.69, .70, .597, 1.001), (73.44, 67.84, .607, 3.561),
            (29.64, 43.94, .734, 3.077), (244.14, 479.90, .708, 4.566), (10.08, 28.64, .853, 2.650),
            (51.62, 203.71, .853, 3.877), (3.69, 20.81, .925, 2.376), (95.67, 839.53, .911, 4.549)]
    for p_a, p_b, x_b, total in rows:
        state = model.state(np.array([p_a, p_b]) * 1e-5)
        assert state["x"][1] == pytest.approx(x_b, abs=1.5e-3)
        assert state["n"].sum() == pytest.approx(total, abs=2e-3)


def test_mpda_reproduces_thesis_table_11():
    """Acetone (A, DR) + water (B, DA with n = 2.9) on U-02 at 293.15 K: Tables 9, 11 and 17."""
    acetone = thesis_isotherm(0.465e-3, 0.784 * 16.24e3, 73.31e-6, 2.471e4)
    water = thesis_isotherm(0.448e-3, 1450., 18.08e-6, 2337., exponent=2.9)
    model = IASTModel([acetone, water])
    rows = [(181.67, 832.74, .544), (212.68, 888.84, .527), (192.80, 950.17, .492), (201.55, 1014.91, .465),
            (216.88, 1123.26, .423), (236.02, 1262.22, .373), (291.29, 1408.61, .335), (206.10, 1427.58, .300),
            (79.89, 1356.63, .252), (30.69, 1303.33, .207), (16.64, 1332.59, .157), (4.72, 1328.73, .090),
            (2.66, 1356.41, .058), (3.14, 1605.69, .022), (3.20, 1675.66, .016)]
    for p_a, p_b, x_a in rows:
        assert model.state(np.array([p_a, p_b]) * 1e-5)["x"][0] == pytest.approx(x_a, abs=1.5e-3)


def test_independent_coadsorption_reproduces_thesis_table_13():
    """Benzene (A, DR) + water (B, two-term DA of eq 15, Table 12) on U-02: eqs 50 and 51 and Table 13.

    The thesis gives volumes and calculates the relative pressures; here the printed calculated relative
    pressures give back the volumes.
    """
    w0 = 0.448
    benzene = DubininAstakhov(w0, 1.0, 17.00e3 / (R * T), 2.0)

    def log_theta_water(relative):
        a = -R * T * math.log(relative)
        return math.log(0.052 * math.exp(-(a / 4.37e3) ** 2) + 0.948 * math.exp(-(a / 1.20e3) ** 3.8))

    rows = [(.054, .150, 1.08e-4, .608), (.111, .150, 9.64e-4, .622), (.169, .149, 5.11e-3, .642),
            (.224, .150, 2.38e-2, .675), (.111, .007, 2.80e-4, .184), (.110, .101, 5.67e-4, .588),
            (.111, .182, 1.45e-3, .643), (.110, .266, 7.03e-3, .710), (.110, .301, 2.31e-2, .753),
            (.051, .301, 7.74e-4, .701), (.133, .301, 1.06e-1, .801), (.334, .025, 3.40e-2, .568),
            (.333, .063, 7.07e-2, .646), (.334, .114, 8.92e-1, .929), (.063, .224, 3.90e-4, .653),
            (.064, .301, 1.76e-3, .709), (.064, .370, 4.57e-2, .812)]
    for w_a, w_b, h_a, h_b in rows:
        fractions = independent_coadsorption(benzene.log_filling(math.log(h_a))[0], log_theta_water(h_b))
        np.testing.assert_allclose(w0 * np.array(fractions), (w_a, w_b), atol=1.5e-3)


def test_fit_recovers_parameters():
    for truth in GASES:
        fitted = fit_dubinin(PRESSURES, truth.loading(PRESSURES))
        np.testing.assert_allclose((fitted.capacity, fitted.saturation, fitted.scale, fitted.exponent),
                                   (truth.capacity, truth.saturation, truth.scale, truth.exponent), rtol=1e-5)
    fitted = fit_dubinin(PRESSURES, GASES[0].loading(PRESSURES), exponent=2.0)
    np.testing.assert_allclose((fitted.capacity, fitted.saturation, fitted.scale), (4.0, 30.0, 2.5), rtol=1e-6)


def test_iast_workflows():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    predict = train("IAST_DA", pure)
    state = np.array([0.6, 1.9])
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), IASTModel(GASES).state(state)["n"], rtol=1e-5)
    assert not outside
    assert predict([15., 15.])[2]
    # Pure limit, component order and two identical gases.
    assert predict([0.7, 0.])[:2] == pytest.approx((GASES[0].loading(0.7), 0.), rel=1e-5)
    np.testing.assert_allclose(train("IAST_DA", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-8)
    same = train("IAST_DR", [pure[0], pure[0]])
    np.testing.assert_allclose(same([0.3, 0.9])[:2], np.array([0.25, 0.75]) * GASES[0].loading(1.2), rtol=1e-6)
    # IAST is thermodynamically consistent: d(q1)/d(ln f2) = d(q2)/d(ln f1).
    step = 1e-5
    up, down = predict(state * [1, math.exp(step)]), predict(state * [1, math.exp(-step)])
    right, left = predict(state * [math.exp(step), 1]), predict(state * [math.exp(-step), 1])
    assert (up[0] - down[0]) / (2 * step) == pytest.approx((right[1] - left[1]) / (2 * step), rel=1e-5)


def test_independent_coadsorption_workflow():
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    predict = train("ICA_DA", pure)
    state = np.array([0.6, 1.9])
    theta = [gas.loading(v) / gas.capacity for gas, v in zip(GASES, state)]
    shared = 1 - theta[0] * theta[1]
    expected = (4.0 * theta[0] * (1 - theta[1]) / shared, 3.0 * theta[1] * (1 - theta[0]) / shared)
    q1, q2, outside = predict(state)
    np.testing.assert_allclose((q1, q2), expected, rtol=1e-5)
    assert not outside and predict([25., 1.])[2]
    assert predict([0.7, 0.])[:2] == pytest.approx((GASES[0].loading(0.7), 0.), rel=1e-5)
    np.testing.assert_allclose(train("ICA_DA", pure[::-1])(state[::-1])[:2][::-1], (q1, q2), rtol=1e-8)
    # Two identical gases at equal fugacity: each fills theta / (1 + theta), not the pure-component isotherm at 2 f.
    same = train("ICA_DA", [pure[0], pure[0]])
    filled = GASES[0].loading(0.5) / 4.0
    np.testing.assert_allclose(same([0.5, 0.5])[:2], [4.0 * filled / (1 + filled)] * 2, rtol=1e-5)


def test_langmuir_fillings_give_extended_langmuir():
    for b1, b2, f1, f2 in ((0.3, 2.0, 1.5, 0.4), (5.0, 0.01, 0.2, 30.)):
        theta = (b1 * f1 / (1 + b1 * f1), b2 * f2 / (1 + b2 * f2))
        fractions = independent_coadsorption(math.log(theta[0]), math.log(theta[1]))
        denominator = 1 + b1 * f1 + b2 * f2
        np.testing.assert_allclose(fractions, (b1 * f1 / denominator, b2 * f2 / denominator), rtol=1e-13)


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_dubinin([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="q0 > 0"):
        DubininAstakhov(1., 1., -1., 2.)
    with pytest.raises(ValueError, match="exponent"):
        fit_dubinin(PRESSURES, GASES[0].loading(PRESSURES), exponent=0.5)
    with pytest.raises(ValueError, match="undefined"):
        independent_coadsorption(0., 0.)
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_X", [])
    pure = [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES]
    with pytest.raises(ValueError, match="undefined"):
        train("ICA_DA", pure)([40., 90.])
    with pytest.raises(ValueError, match="nonnegative"):
        train("ICA_DA", pure)([-1., 1.])
