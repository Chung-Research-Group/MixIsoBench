import unittest

import numpy as np

from mixture_isotherms.core._cohort_equations import multisite, multisite_pure, sized_langmuir
from mixture_isotherms.langmuir.multiregion import fit_multisite_pure, mrel, mr_msl, train


class MultiregionLangmuirTests(unittest.TestCase):
    def test_bai_yang_fig1(self):
        # Table 1, ethane/methane at 293.15 K. The authors use kPa.
        capacity = [3.876, 2.588]
        affinity = np.array([0.0412, 0.00458]) * 100
        f = 1.022 * np.array([0.2, 0.8])
        q = mrel(f, capacity, affinity)
        # Read from the solid curves of Fig. 1a,b at y_ethane = 0.20.
        self.assertAlmostEqual(q[0] / q.sum(), 0.78, delta=0.015)
        self.assertAlmostEqual(q.sum(), 2.0, delta=0.05)

    def test_distinct_from_existing_filling_orders(self):
        qsat, b, f = np.array([1., 2.]), np.ones(2), np.ones(2)
        q = mrel(f, qsat, b)
        np.testing.assert_allclose(q, [1/3, 5/6])
        for order in ["P1", "P2"]:
            self.assertFalse(np.allclose(q, sized_langmuir(f, qsat, b, order)))

    def test_equal_capacities_ternary_and_pure_limits(self):
        f = np.array([[1., 2., 3.], [5., 0., 0.], [0., 0., 0.]])
        b = np.array([0.8, 1.2, 0.5])
        u = f * b
        np.testing.assert_allclose(mrel(f, [2., 2., 2.], b),
                                   2*u / (1 + u.sum(axis=1, keepdims=True)))
        # Three unequal capacities produce three distinct accessibility regions.
        q = mrel(np.ones(3), [2., 1., 4.], np.ones(3))
        np.testing.assert_allclose(q, [1/4 + 1/3, 1/4, 1/4 + 1/3 + 1])
        np.testing.assert_allclose(mrel([0, 0, 2], [2., 1., 4.], b), [0, 0, 2])

    def test_reciprocity_and_permutation(self):
        f, qsat, b = np.array([2.1, 3.4]), [2., 1.], [0.4, 3.]
        np.testing.assert_allclose(mrel(f[::-1], qsat[::-1], b[::-1]), mrel(f, qsat, b)[::-1])
        h = 1e-5
        deriv = [(mrel(f*np.exp(d), qsat, b) - mrel(f*np.exp(-d), qsat, b))/(2*h)
                 for d in h*np.eye(2)]
        self.assertAlmostEqual(deriv[0][1], deriv[1][0], places=9)

    def test_training_and_extreme_input(self):
        f = np.geomspace(0.001, 10., 16)
        pure = [(f, q*b*f/(1+b*f)) for q, b in [(2., 3.), (5., 0.5)]]
        predictor = train("MREL", pure)
        a, b, extra = predictor([0.6, 0.2])
        np.testing.assert_allclose([a, b], mrel([0.6, 0.2], [2., 5.], [3., .5]), rtol=1e-6)
        self.assertFalse(extra)
        self.assertTrue(predictor([20, 0])[2])
        self.assertFalse(predictor([0, 0])[2])
        np.testing.assert_allclose(mrel([1e300, 1e300], [1., 1.], [1e300, 1e300]),
                                   [0.5, 0.5], rtol=1e-12)
        for f_bad in [[-1., 0.], [float("nan"), 0.], [1.]]:
            with self.assertRaises(ValueError):
                predictor(f_bad)


class MultiregionMultisiteTests(unittest.TestCase):
    def test_bai_deng_yang_binary_curves(self):
        # Fig. 3, CO2/propane on H-mordenite at 303.15 K, then Fig. 1,
        # CO2/ethylene on 13X at 298.15 K. Table 1 lists K in kPa^-1.
        for p, cap, k, n, x, total in (
                (.4086, [5.261, 1.702], [.1007, .8469], [6.782, 4.591], .55, 1.98),
                (1.378, [6.139, 4.332], [.2272, .4159], [3.584, 4.036], .60, 3.80)):
            q = mr_msl([p/2, p/2], cap, np.array(k)*100, n)
            # Graph-reading tolerances for the solid MR-MSL curves.
            self.assertAlmostEqual(q[0]/q.sum(), x, delta=.015)
            self.assertAlmostEqual(q.sum(), total, delta=.05)

    def test_one_site_limit_common_inventory_and_pure_axes(self):
        f = np.array([[.3, .7], [0, 1], [0, 0], [2, 0]])
        qsat, k = np.array([2., 1.]), np.array([.8, 2.])
        np.testing.assert_allclose(mr_msl(f, qsat, k, [1, 1]), mrel(f, qsat, k))
        n = np.array([2., 4.])
        expected = [multisite(state, 4., n, k/n) for state in f]
        np.testing.assert_allclose(mr_msl(f, qsat, k, n), expected)
        # Oxygen and carbon monoxide, as in Table 1, need not give equal site inventories.
        cap, k, n = np.array([3.662, 4.468]), np.array([.1393, 3.826]), np.array([1.862, 3.55])
        q = mr_msl(f, cap, k, n)
        self.assertAlmostEqual(q[1, 1], multisite_pure(np.array([1.]), cap[1]*n[1], n[1], k[1]/n[1])[0])
        self.assertAlmostEqual(q[3, 0], multisite_pure(np.array([2.]), cap[0]*n[0], n[0], k[0]/n[0])[0])

    def test_region_order_uses_site_inventory_and_reciprocity(self):
        cap, k, n = np.array([4., 2.]), np.array([.8, 2.]), np.array([1., 5.])
        f = np.array([1.3, .6])
        # A has larger molecular capacity but only B enters the second region.
        independent = multisite(f, 4., n, k/n)
        independent[1] += multisite_pure(f[1:], 6., n[1], k[1]/n[1])[0]
        np.testing.assert_allclose(mr_msl(f, cap, k, n), independent)
        np.testing.assert_allclose(mr_msl(f[::-1], cap[::-1], k[::-1], n[::-1]), independent[::-1])
        h = 1.e-5
        jac = [(mr_msl(f*np.exp(d), cap, k, n)-mr_msl(f*np.exp(-d), cap, k, n))/(2*h)
               for d in h*np.eye(2)]
        self.assertAlmostEqual(jac[0][1], jac[1][0], places=9)

    def test_independent_unary_fitting_and_batch(self):
        f = np.geomspace(.001, 10, 41)
        params = np.array([[3., 1., 2.], [2., 3., 4.]])
        pure = [(f, multisite_pure(f, cap*n, n, k/n)) for cap, k, n in params]
        model = train("MR_MSL", pure)
        np.testing.assert_allclose(model.parameters, params, rtol=1.e-6)
        states = np.array([[.3, .6], [11., 0.], [0., 0.]])
        q, flags = model.states(states)
        np.testing.assert_allclose(q, [model(v)[:2] for v in states])
        np.testing.assert_array_equal(flags, [False, True, False])
        with self.assertRaises(ValueError):
            fit_multisite_pure([.1, 1.], [1., 2.])
        with self.assertRaises(ValueError):
            mr_msl([1.], [2.], [1.], [.5])
