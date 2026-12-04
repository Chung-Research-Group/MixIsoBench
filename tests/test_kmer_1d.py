import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from mixture_isotherms.core._cohort_equations import multisite
from mixture_isotherms.core._solution import IASTModel
from mixture_isotherms.adsorbed_solution.kmer_1d import KmerLattice, RodIsotherm, fit_pure_pair, train

OPEN = [[0., np.inf], [0., np.inf]]
PRESSURES = np.geomspace(1e-3, 30., 24)
DENSITY = 4.
HENRY = np.array([0.8, 2.5])
LENGTHS = np.array([1.5, 3.])
# Fig. 2 of the paper (methane s = 1, ethane k = 2, T = 250 K): beta eps and beta mu0 of the caption.
BETA_EPS = np.array([-14.77, -22.81])
BETA_MU0 = np.array([-25.83, -26.77])


def model(density=DENSITY, henry=HENRY, lengths=LENGTHS, windows=OPEN):
    return KmerLattice(density, henry, lengths, windows)


def printed_residuals(theta, lengths, activity):
    """Left side minus right side of eqs 14 and 15, with exp(-beta Phi_i) = K_i f_i (eq 16)."""
    vacant = 1. - theta.sum()
    d = 1. - np.sum((lengths - 1.) / lengths * theta)
    return np.log(theta / lengths) + (lengths - 1.) * np.log(d) - lengths * np.log(vacant) - np.log(activity)


def test_solution_satisfies_eqs_14_and_15():
    rng = np.random.default_rng(7)
    for _ in range(40):
        lengths = 1. + 6. * rng.random(2)
        henry = np.exp(rng.normal(0., 2., 2))
        f = np.exp(rng.normal(0., 3., 2))
        theta = model(henry=henry, lengths=lengths).coverages(f)
        assert theta.sum() < 1.
        np.testing.assert_allclose(printed_residuals(theta, lengths, henry * f), 0., atol=1e-9)


def test_pure_isotherm_is_eq_14_with_one_gas():
    gas = RodIsotherm(DENSITY, 0.8, 2.5)
    theta = np.linspace(0.02, 0.97, 30)
    # Eq 14 with theta_k = 0 gives the fugacity of each coverage.
    f = (theta / 2.5) * (1. - 1.5 / 2.5 * theta) ** 1.5 / (1. - theta) ** 2.5 / 0.8
    np.testing.assert_allclose(gas.loading(f), DENSITY * theta / 2.5, rtol=1e-12)
    # Saturation at M / s and the spreading pressure is the integral of q d ln f.
    assert gas.loading(1e40)[0] == pytest.approx(DENSITY / 2.5, rel=1e-12)
    integral = quad(lambda v: gas.loading(math.exp(v))[0], -60., math.log(5.), epsabs=0., epsrel=1e-12, limit=200)[0]
    assert gas.spreading_pressure(5.) == pytest.approx(integral, rel=1e-9)
    value, slope, _ = gas.evaluate_log(math.log(0.7))
    step = 1e-6
    numeric = (gas.evaluate_log(math.log(0.7) + step)[0] - gas.evaluate_log(math.log(0.7) - step)[0]) / (2 * step)
    assert slope == pytest.approx(numeric, rel=1e-7)
    assert value == pytest.approx(gas.loading(0.7)[0], rel=1e-12)


def test_crossing_coverage_of_fig_2_is_0_4998():
    # Lengths 1 and 2, coverages (site density 1), equimolar gas. Eq 17 defines A, eq 19 gives theta*.
    henry = np.exp(BETA_MU0 - BETA_EPS)
    lattice = KmerLattice(1., henry, [1., 2.], OPEN)

    def gap(log_p):
        theta = lattice.coverages([0.5 * math.exp(log_p)] * 2)
        return theta[0] - theta[1]

    log_p = brentq(gap, 10., 30., xtol=1e-13)
    theta = lattice.coverages([0.5 * math.exp(log_p)] * 2)
    s, k = 1., 2.
    a = math.exp((BETA_EPS[1] - BETA_EPS[0]) - (BETA_MU0[1] - BETA_MU0[0]))
    root = (s * a / k) ** (1. / (k - s))
    eq_19 = (1. - root) / (2. - ((k - 1.) / k + (s - 1.) / s) * root)
    assert theta[0] == pytest.approx(eq_19, rel=1e-9)
    assert round(theta[0], 4) == 0.4998
    # Below the crossing ethane covers more sites, above it methane does (adsorption preference reversal).
    low = lattice.coverages([0.5 * math.exp(log_p - 2.)] * 2)
    high = lattice.coverages([0.5 * math.exp(log_p + 2.)] * 2)
    assert low[1] > low[0] and high[0] > high[1]


def test_monomer_mixture_of_fig_1_and_eq_18():
    # s = k = 1, beta(eps_s - mu0_s) = -2 and beta(eps_k - mu0_k) = -4: theta_s / theta_k = exp(-2) at each pressure.
    lattice = KmerLattice(1., [math.exp(2.), math.exp(4.)], [1., 1.], OPEN)
    for p in (1e-4, 1e-2, 1., 1e3):
        theta = lattice.coverages([p, p])
        assert theta[0] / theta[1] == pytest.approx(math.exp(-2.), rel=1e-12)
    theta = lattice.coverages([1e8, 1e8])
    np.testing.assert_allclose(theta, [0.1192, 0.8808], atol=1e-4)


def test_equals_iast_with_the_same_pure_isotherms():
    lattice = model()
    reference = IASTModel(lattice.pure_isotherms())
    for f in ([0.05, 0.05], [0.5, 3.], [8., 0.2], [20., 20.], [1e-4, 5.]):
        state = reference.state(f)
        q1, q2, _ = lattice(f)
        np.testing.assert_allclose([q1, q2], state["n"], rtol=1e-9)
        np.testing.assert_allclose(lattice.state(f)[1], state["P0"], rtol=1e-9)


def test_unit_lengths_give_extended_langmuir():
    lattice = model(lengths=[1., 1.])
    for f in ([0.1, 0.4], [3., 0.02], [10., 10.]):
        f = np.array(f)
        expected = DENSITY * HENRY * f / (1. + HENRY @ f)
        np.testing.assert_allclose(lattice(f)[:2], expected, rtol=1e-12)


def test_differs_from_multisite_langmuir():
    # Nitta's form with the same site density, Henry constants and saturation loadings M / s.
    lattice = model()
    f = np.array([0.6, 0.3])
    nitta = multisite(f, DENSITY, LENGTHS, HENRY)
    ours = np.array(lattice(f)[:2])
    assert np.max(np.abs(ours / nitta - 1.)) > 0.05
    # The two forms agree in the Henry's law region.
    small = np.array([1e-7, 2e-7])
    np.testing.assert_allclose(lattice(small)[:2], multisite(small, DENSITY, LENGTHS, HENRY), rtol=1e-5)


def test_pure_limit_and_henry_limit():
    lattice = model()
    for gas in range(2):
        for p in (1e-3, 0.4, 25.):
            f = np.zeros(2)
            f[gas] = p
            q = lattice(f)
            assert q[1 - gas] == 0.
            assert q[gas] == pytest.approx(lattice.pure_loading(gas, p)[0], rel=1e-12)
    f = np.array([1e-8, 3e-8])
    np.testing.assert_allclose(np.array(lattice(f)[:2]) / f, DENSITY * HENRY, rtol=1e-6)
    assert lattice([0., 0.])[:2] == (0., 0.)


def test_two_identical_gases():
    lattice = model(henry=[1.3, 1.3], lengths=[2.2, 2.2])
    for f in ([0.2, 0.5], [4., 1.]):
        q1, q2, _ = lattice(f)
        assert q1 / q2 == pytest.approx(f[0] / f[1], rel=1e-12)
        assert q1 + q2 == pytest.approx(lattice.pure_loading(0, sum(f))[0], rel=1e-12)


def test_component_order():
    lattice = model()
    swapped = model(henry=HENRY[::-1], lengths=LENGTHS[::-1])
    for f in ([0.2, 0.5], [4., 1e-3], [30., 30.]):
        q = lattice(f)
        r = swapped(f[::-1])
        assert q[0] == pytest.approx(r[1], rel=1e-12) and q[1] == pytest.approx(r[0], rel=1e-12)


def test_thermodynamic_consistency():
    lattice = model()
    step = 1e-6
    for f in ([0.2, 0.5], [4., 1.], [0.01, 20.]):
        f = np.array(f)
        up1, down1 = lattice(f * [math.exp(step), 1.]), lattice(f * [math.exp(-step), 1.])
        up2, down2 = lattice(f * [1., math.exp(step)]), lattice(f * [1., math.exp(-step)])
        dq2_dlnf1 = (up1[1] - down1[1]) / (2 * step)
        dq1_dlnf2 = (up2[0] - down2[0]) / (2 * step)
        assert dq1_dlnf2 == pytest.approx(dq2_dlnf1, rel=1e-6)
        assert dq1_dlnf2 < 0.


def test_refit_of_generated_pure_data():
    truth = model()
    pure = [(PRESSURES, truth.pure_loading(g, PRESSURES)) for g in range(2)]
    fitted = train("IAST_kmer_1D", pure)
    assert fitted.site_density == pytest.approx(DENSITY, rel=1e-5)
    np.testing.assert_allclose(fitted.henry, HENRY, rtol=1e-5)
    np.testing.assert_allclose(fitted.lengths, LENGTHS, rtol=1e-5)
    for f in ([0.2, 0.5], [4., 1.], [10., 25.]):
        np.testing.assert_allclose(fitted(f)[:2], truth(f)[:2], rtol=1e-5)
    # The flag tests the reference fugacities F_i = f_i / x_i, as in the IAST workflows.
    assert fitted([0.2, 0.5])[2] is False and fitted([4., 1.])[2] is False
    assert fitted([10., 25.])[2] is True                    # F_2 = 72 bar, above the data
    assert fitted([1e-5, 1e-5])[2] is True


def test_supplied_lengths_and_site_density():
    truth = model(lengths=[1., 2.])
    pure = [(PRESSURES, truth.pure_loading(g, PRESSURES)) for g in range(2)]
    fitted = train("IAST_kmer_1D", pure, model_inputs={"lengths": [1, 2]})
    np.testing.assert_array_equal(fitted.lengths, [1., 2.])
    assert fitted.site_density == pytest.approx(DENSITY, rel=1e-6)
    fixed = train("IAST_kmer_1D", pure, model_inputs={"lengths": [1, 2], "site_density_mol_kg": DENSITY})
    np.testing.assert_allclose(fixed.henry, HENRY, rtol=1e-6)
    # Calibration data are not used.
    calibrated = train("IAST_kmer_1D", pure, calibration=(np.ones((1, 2)), np.ones((1, 2))),
                       model_inputs={"lengths": [1, 2]})
    assert calibrated.site_density == pytest.approx(fitted.site_density, rel=1e-12)


def test_bad_input():
    truth = model()
    pure = [(PRESSURES, truth.pure_loading(g, PRESSURES)) for g in range(2)]
    with pytest.raises(ValueError, match="Unknown"):
        train("multisite_Langmuir", pure)
    with pytest.raises(ValueError, match="Four distinct"):
        train("IAST_kmer_1D", [(PRESSURES[:3], pure[0][1][:3]), pure[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        train("IAST_kmer_1D", [(PRESSURES, -pure[0][1]), pure[1]])
    with pytest.raises(ValueError, match="Two pure"):
        train("IAST_kmer_1D", pure[:1])
    with pytest.raises(ValueError, match="model_inputs"):
        train("IAST_kmer_1D", pure, model_inputs={"length": [1, 2]})
    with pytest.raises(ValueError, match="lengths"):
        train("IAST_kmer_1D", pure, model_inputs={"lengths": [0.5, 2]})
    with pytest.raises(ValueError, match="saturation"):
        train("IAST_kmer_1D", pure, model_inputs={"site_density_mol_kg": 1.})
    with pytest.raises(ValueError, match="lines"):
        line = 0.01 * PRESSURES
        train("IAST_kmer_1D", [(PRESSURES, line), (PRESSURES, 2. * line)])
    lattice = fit_pure_pair(pure)
    for bad in ([1.], [1., -1.], [np.nan, 1.], [[1., 2.]]):
        with pytest.raises(ValueError, match="fugacities"):
            lattice(bad)
    with pytest.raises(ValueError):
        KmerLattice(1., [1., 1.], [0.5, 1.], OPEN)
