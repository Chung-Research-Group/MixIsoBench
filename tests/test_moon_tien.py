import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.langmuir.marczewski import MatchedUnilan
from mixture_isotherms.adsorbed_solution.moon_tien import KINDS, SiteMatched, deviation, fit_matching, local_iast, train
from mixture_isotherms.adsorbed_solution.unilan import Unilan

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
# Rows (m, centre = 1 / c*, s) of two gases with different capacities and widths.
PARAMETERS = np.array([[2.2, 0.8, 3.0], [3.1, 4.0, 1.2]])
STATES = ([0.6, 1.9], [5., 0.1], [0.02, 3.], [2., 15.])


def langmuir(f, m, c):
    return m * c * f / (1. + c * f)                                                    # eq 4


def local_loadings(f, level, partner, p=PARAMETERS):
    """Eqs 14 to 16 at one site by an independent IAST solver."""
    constants = [math.exp(p[i, 2] * (2. * v - 1.)) / p[i, 1] for i, v in enumerate((level, partner))]
    return IASTModel([PureIsotherm("L", (p[i, 0], constants[i])) for i in (0, 1)]).state(f)["n"]


def eq_11_by_quadrature(f, kind, shift, p=PARAMETERS):
    """Eq 11 with eq 18, integrated over the coordinate of each gas with scipy quad."""
    def partner(level):
        return level - shift if kind == "RSM" else 1. - level + shift

    def inverse(level):
        return level + shift if kind == "RSM" else 1. - level + shift

    def local(gas, level):
        other = partner(level) if gas == 0 else inverse(level)
        if 0. <= other <= 1.:
            pair = (level, other) if gas == 0 else (other, level)
            return local_loadings(f, *pair, p)[gas]
        return langmuir(f[gas], p[gas, 0], math.exp(p[gas, 2] * (2. * level - 1.)) / p[gas, 1])

    breaks = sorted({min(1., max(0., v)) for v in (shift, 1. + shift, -shift, 1. - shift)})
    return [quad(lambda v: local(gas, v), 0., 1., points=breaks, epsabs=1e-12, epsrel=1e-10, limit=200)[0]
            for gas in (0, 1)]


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def test_pure_isotherm_is_equation_8_and_its_henry_constant_is_equation_10c():
    # Eq 8 is the integral of eq 4 over the uniform distribution of eq 6, in the coordinate L of eq 13.
    m, centre, s = PARAMETERS[0]
    for f in (1e-3, 0.4, 30.):
        integral = quad(lambda v: langmuir(f, m, math.exp(s * (2. * v - 1.)) / centre), 0., 1., epsabs=1e-13)[0]
        assert Unilan(m, centre, s).loading(f) == pytest.approx(integral, rel=1e-10)
        assert (m / (2. * s) * math.log((1. + math.exp(s) * f / centre) / (1. + math.exp(-s) * f / centre))
                == pytest.approx(integral, rel=1e-10))
    # Table 1 of the paper, CO2 at 303.15 K: sigma* = sqrt(3) sigma / R T (eq 9a), sigma = 4.076 kJ/mol.
    assert math.sqrt(3.) * 4076. / (8.314 * 303.15) == pytest.approx(2.801, abs=2e-3)
    model = SiteMatched(PARAMETERS, "CSM", -0.2, WINDOWS)
    q1, q2, _ = model([1e-9, 2e-9])
    for q, f, (m, centre, s) in zip((q1, q2), (1e-9, 2e-9), PARAMETERS):
        assert q / f == pytest.approx(m / centre * math.sinh(s) / s, rel=1e-6)          # eq 10c


def test_local_iast_is_equations_14_to_16():
    a1, a2 = np.array([0.7, 1e-6, 40.]), np.array([2.3, 5., 1e-5])
    q1, q2, psi = local_iast(a1, a2, 2.0, 3.5)
    reference = IASTModel([PureIsotherm("L", (2.0, 1.0)), PureIsotherm("L", (3.5, 1.0))])
    for i in range(3):
        np.testing.assert_allclose((q1[i], q2[i]), reference.state([a1[i], a2[i]])["n"], rtol=1e-10)
        # Eq 16: sum c_i P_i / [exp(pi / m_i) - 1] = 1.
        assert a1[i] / math.expm1(psi[i] / 2.) + a2[i] / math.expm1(psi[i] / 3.5) == pytest.approx(1., rel=1e-12)


@pytest.mark.parametrize("kind,shift", [("RSM", 0.), ("RSM", 0.3), ("RSM", -0.45), ("CSM", 0.), ("CSM", -0.1),
                                        ("CSM", 0.6)])
def test_mixture_is_equation_11_with_site_matching_18(kind, shift):
    model = SiteMatched(PARAMETERS, kind, shift, WINDOWS)
    for f in STATES[:3]:
        np.testing.assert_allclose(model(f)[:2], eq_11_by_quadrature(f, kind, shift), rtol=1e-8)


def test_limits_of_the_site_matching():
    for kind in KINDS:
        for shift in (-0.3, 0.5):
            model = SiteMatched(PARAMETERS, kind, shift, WINDOWS)
            for f in (1e-4, 0.7, 30.):
                assert model([f, 0.])[:2] == pytest.approx((Unilan(*PARAMETERS[0]).loading(f), 0.), rel=1e-12)
                assert model([0., f])[:2] == pytest.approx((0., Unilan(*PARAMETERS[1]).loading(f)), rel=1e-12)
            assert model([0., 0.])[:2] == (0., 0.)
        # |S| = 1: the gases occupy different sites and the mixture is the sum of the pure-component isotherms.
        for shift in (-1., 1.):
            for f in STATES:
                np.testing.assert_allclose(SiteMatched(PARAMETERS, kind, shift, WINDOWS)(f)[:2],
                                           [Unilan(*PARAMETERS[i]).loading(f[i]) for i in (0, 1)], rtol=1e-12)
    # Equal capacities: local IAST of Langmuir isotherms is local extended Langmuir (HEL_matched_U).
    equal = PARAMETERS.copy()
    equal[1, 0] = equal[0, 0]
    for f in STATES:
        np.testing.assert_allclose(SiteMatched(equal, "RSM", 0., WINDOWS)(f)[:2],
                                   MatchedUnilan(equal, WINDOWS)(f)[:2], rtol=1e-10)


def test_identical_gases_order_and_reciprocity():
    same = SiteMatched(np.array([PARAMETERS[0], PARAMETERS[0]]), "RSM", 0., WINDOWS)
    for f1, f2 in ([0.3, 0.9], [4., 1e-6]):
        np.testing.assert_allclose(same([f1, f2])[:2], np.array([f1, f2]) / (f1 + f2)
                                   * Unilan(*PARAMETERS[0]).loading(f1 + f2), rtol=1e-10)
    for kind, shift, swapped in (("RSM", 0.3, -0.3), ("CSM", -0.2, -0.2)):
        # Eqs 21a and 21b: S_21 = -S_12 and S'_21 = S'_12.
        model = SiteMatched(PARAMETERS, kind, shift, WINDOWS)
        other = SiteMatched(PARAMETERS[::-1], kind, swapped, WINDOWS[::-1])
        for f in STATES:
            np.testing.assert_allclose(other(f[::-1])[:2][::-1], model(f)[:2], rtol=1e-10)
            # The mixture is a sum of local ideal adsorbed solutions, so the cross derivatives are equal.
            d12, d21 = reciprocity(model, f)
            assert d12 == pytest.approx(d21, rel=1e-6, abs=1e-10)


def test_training_and_calibration_recover_the_parameters():
    pure = [(PRESSURES, Unilan(*row).loading(PRESSURES)) for row in PARAMETERS]
    matched = train("HIAS_U_matched", pure)
    np.testing.assert_allclose(matched.parameters, PARAMETERS, rtol=1e-6)
    assert (matched.kind, matched.shift) == ("RSM", 0.)
    state = np.array([0.6, 1.9])
    assert not matched(state)[2]
    assert matched([0.6, 200.])[2]
    truth = SiteMatched(PARAMETERS, "CSM", -0.137, WINDOWS)
    f = np.array([[0.2, 1.8], [1., 1.], [1.8, 0.2], [5., 5.], [0.05, 0.1]])
    calibration = (f, np.array([truth.state(row)[0] for row in f]))
    model = train("HIAS_U_SM", pure, calibration)
    assert model.kind == "CSM"
    assert model.shift == pytest.approx(-0.137, abs=1e-4)
    assert deviation(model, calibration) < 1e-6
    np.testing.assert_allclose(model(state)[:2], truth(state)[:2], rtol=1e-4)


def test_rejects_bad_input():
    pure = [(PRESSURES, Unilan(*row).loading(PRESSURES)) for row in PARAMETERS]
    with pytest.raises(ValueError, match="Unknown"):
        train("HIAS_X", pure)
    with pytest.raises(ValueError, match="calibration"):
        train("HIAS_U_SM", pure)
    with pytest.raises(ValueError, match="shape"):
        fit_matching(PARAMETERS, WINDOWS, (np.ones((3, 2)), np.ones(3)))
    with pytest.raises(ValueError, match="RSM or CSM"):
        SiteMatched(PARAMETERS, "XSM", 0., WINDOWS)
    with pytest.raises(ValueError, match=r"\|S\| <= 1"):
        SiteMatched(PARAMETERS, "RSM", 1.2, WINDOWS)
    with pytest.raises(ValueError, match="Four distinct"):
        train("HIAS_U_matched", [([1., 2., 3.], [.3, .5, .6]), pure[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        SiteMatched(PARAMETERS, "RSM", 0., WINDOWS)([-1., 1.])
