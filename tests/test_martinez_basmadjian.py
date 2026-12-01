import math

import numpy as np
import pytest

from mixture_isotherms.core._cohort_equations import multisite
from mixture_isotherms.lattice.martinez_basmadjian import (Interacting, critical_interaction, fit_interaction, fit_pure,
                                                           pure_coverage, pure_log_fugacity, train)

PRESSURES = np.geomspace(1e-3, 20., 25)
WINDOWS = np.array([[1e-3, 20.], [1e-3, 20.]])
CAPACITY = 2.5
# Rows (ln M bar, r, w = r W_ii / kT): gas 1 with lateral repulsion, gas 2 with attraction.
ROWS = np.array([[math.log(0.5), 2.0, 1.5], [math.log(3.0), 1.3, -1.0]])
KAPPA = 0.7
STATES = ([0.6, 1.9], [5., 0.1], [0.02, 3.], [2., 15.])


def eq_12(theta, rows=ROWS, kappa=KAPPA):
    """Eq 12 written term by term with W_ii / kT = w_i / r_i and W_12 / kT = kappa / (r_1 r_2)."""
    (lm1, r1, w1), (lm2, r2, w2) = rows
    t1, t2 = theta
    w11, w22, w12 = w1 / r1, w2 / r2, kappa / (r1 * r2)
    vacant = 1. - t1 - t2
    return (math.exp(lm1) * t1 / vacant ** r1 * math.exp(r1 * w11 * t1 + r1 * w12 * t2),
            math.exp(lm2) * t2 / vacant ** r2 * math.exp(r2 * w22 * t2 + r2 * w12 * t1))


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def test_solution_satisfies_equation_12_and_equation_8():
    model = Interacting(CAPACITY, ROWS, KAPPA, WINDOWS)
    for f in STATES:
        theta = model.coverage(f)
        np.testing.assert_allclose(eq_12(theta), f, rtol=1e-11)
        np.testing.assert_allclose(model(f)[:2], CAPACITY * theta / ROWS[:, 1], rtol=1e-14)
    for lm, r, w in ROWS:
        theta = pure_coverage(PRESSURES, lm, r, w)
        np.testing.assert_allclose(np.exp(pure_log_fugacity(theta, lm, r, w)), PRESSURES, rtol=1e-11)
        np.testing.assert_allclose(math.exp(lm) * theta / (1. - theta) ** r * np.exp(w * theta), PRESSURES,
                                   rtol=1e-11)                                          # eq 8, one gas


def test_without_interaction_it_is_equation_6_the_multisite_langmuir_equation():
    rows = ROWS.copy()
    rows[:, 2] = 0.
    model = Interacting(CAPACITY, rows, 0., WINDOWS)
    for f in STATES:
        # multisite(f, M, a, b) solves a b f vacancy**a = theta with the loading M theta / a.
        np.testing.assert_allclose(model(f)[:2], multisite(np.array(f), CAPACITY, rows[:, 1],
                                                           np.exp(-rows[:, 0]) / rows[:, 1]), rtol=1e-11)


def test_pure_henry_and_identical_gas_limits():
    model = Interacting(CAPACITY, ROWS, KAPPA, WINDOWS)
    for f in (1e-4, 0.7, 30.):
        for i in (0, 1):
            state = [0., 0.]
            state[i] = f
            expected = CAPACITY * pure_coverage(f, *ROWS[i])[0] / ROWS[i, 1]
            assert model(state)[i] == pytest.approx(expected, rel=1e-12)
            assert model(state)[1 - i] == 0.
    q1, q2, _ = model([2e-9, 3e-9])
    assert q1 / 2e-9 == pytest.approx(CAPACITY / (ROWS[0, 1] * math.exp(ROWS[0, 0])), rel=1e-6)
    assert q2 / 3e-9 == pytest.approx(CAPACITY / (ROWS[1, 1] * math.exp(ROWS[1, 0])), rel=1e-6)
    # Identical gases: W_12 = W_11, so kappa = r_1 r_2 W_12 / kT = r w.
    lm, r, w = ROWS[0]
    same = Interacting(CAPACITY, np.array([ROWS[0], ROWS[0]]), r * w, WINDOWS)
    for f1, f2 in ([0.3, 0.9], [4., 1e-3]):
        total = CAPACITY * pure_coverage(f1 + f2, lm, r, w)[0] / r
        np.testing.assert_allclose(same([f1, f2])[:2], np.array([f1, f2]) / (f1 + f2) * total, rtol=1e-10)


def test_component_order_and_reciprocity():
    model = Interacting(CAPACITY, ROWS, KAPPA, WINDOWS)
    swapped = Interacting(CAPACITY, ROWS[::-1], KAPPA, WINDOWS)
    for f in STATES:
        np.testing.assert_allclose(swapped(f[::-1])[:2][::-1], model(f)[:2], rtol=1e-11)
        # The paper derives eq 12 from a partition function, so the cross derivatives must be equal.
        d12, d21 = reciprocity(model, f)
        assert d12 == pytest.approx(d21, rel=1e-6, abs=1e-10)


def test_stable_branch_with_a_strong_unlike_attraction():
    # A strongly attractive unlike interaction gives more than one stationary point at some states.
    model = Interacting(CAPACITY, ROWS, -9., WINDOWS)
    for f in ([0.05, 0.3], [0.3, 0.05], [1., 1.]):
        theta = model.coverage(f)
        np.testing.assert_allclose(eq_12(theta, kappa=-9.), f, rtol=1e-10)
        sites = ROWS[:, 1]
        hessian = (np.diag(sites / theta) + np.outer(sites, sites) / (1. - theta.sum())
                   + np.array([[sites[0] * ROWS[0, 2], -9.], [-9., sites[1] * ROWS[1, 2]]]))
        assert np.all(np.linalg.eigvalsh(hessian) > 0)


def test_fits_recover_the_parameters():
    pure = [(PRESSURES, CAPACITY * pure_coverage(PRESSURES, *row) / row[1]) for row in ROWS]
    capacity, rows, cost = fit_pure(pure)
    assert capacity == pytest.approx(CAPACITY, rel=1e-4)
    np.testing.assert_allclose(rows, ROWS, rtol=1e-3, atol=1e-3)
    assert cost < 1e-14
    truth = Interacting(CAPACITY, ROWS, KAPPA, WINDOWS)
    f = np.array([[0.2, 1.8], [1., 1.], [1.8, 0.2], [0.05, 0.1]])
    calibration = (f, np.array([truth.loading(row) for row in f]))
    # Eqs 13 and 14 are exact for states of the model.
    assert fit_interaction(CAPACITY, ROWS, calibration) == pytest.approx(KAPPA, rel=1e-10)
    model = train("MSL_W_binary", pure, calibration)
    assert model.kappa == pytest.approx(KAPPA, rel=1e-2)
    np.testing.assert_allclose(model([0.6, 1.9])[:2], truth([0.6, 1.9])[:2], rtol=1e-3)
    assert not model([0.6, 1.9])[2]
    assert model([0.6, 25.])[2]


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="monotone"):
        Interacting(CAPACITY, np.array([ROWS[0], [0., 4., critical_interaction(4.)]]), 0., WINDOWS)
    with pytest.raises(ValueError, match="Unknown"):
        train("MSL_X", [])
    pure = [(PRESSURES, CAPACITY * pure_coverage(PRESSURES, *row) / row[1]) for row in ROWS]
    with pytest.raises(ValueError, match="calibration"):
        fit_interaction(CAPACITY, ROWS, None)
    with pytest.raises(ValueError, match="Theta >= 1"):
        fit_interaction(CAPACITY, ROWS, (np.array([[1., 1.]]), np.array([[1.2, 1.]])))
    with pytest.raises(ValueError, match="shape"):
        fit_interaction(CAPACITY, ROWS, (np.ones((2, 2)), np.ones(2)))
    with pytest.raises(ValueError, match="Four distinct"):
        fit_pure([([1., 2., 3.], [.3, .5, .6]), pure[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        Interacting(CAPACITY, ROWS, KAPPA, WINDOWS)([-1., 1.])
