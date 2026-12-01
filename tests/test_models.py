"""Independent checks for fit/mixture calculations in the portable API."""
import math
import unittest

import numpy as np
from scipy.integrate import quad

from mixture_isotherms.core.models import FittedPure, fit_pure, predict


class PureIsothermTests(unittest.TestCase):
    def test_deterministic_pure_fits(self):
        f = np.geomspace(.002, 60, 32)
        systems = [
            ("langmuir", (3., .8)),
            ("dsl", (1.7, 17., 3.1, .32)),
            ("toth", (3.7, .4, .63)),
            ("toth_wide", (2.2, .5, 2.1)),
        ]
        for family, parameters in systems:
            truth = FittedPure(family, parameters, f[0], f[-1])
            q = truth.loading(f)
            fit = fit_pure(family, f[::-1], q[::-1])
            with self.subTest(family=family):
                np.testing.assert_allclose(fit.loading(f), q, rtol=2e-8, atol=1e-12)
                np.testing.assert_allclose(fit.parameters, parameters, rtol=1e-6)
                self.assertEqual(fit.loading(0), 0.)
                self.assertEqual(fit.spreading_pressure(0), 0.)
        first = fit_pure("dsl", f, FittedPure("dsl", systems[1][1], f[0], f[-1]).loading(f))
        second = fit_pure("dsl", f, first.loading(f))
        np.testing.assert_allclose(first.parameters, second.parameters, rtol=1.e-9)
        self.assertGreater(first.parameters[1], first.parameters[3])

    def test_curve_integrals_against_direct_quadrature(self):
        for method, parameters in [("langmuir", (2.5, .72)), ("dsl", (1., 4., 3., .1)),
                                   ("toth", (2., .66, .26)), ("toth_wide", (1.6, 1.2, 3.8))]:
            model = FittedPure(method, parameters, 1e-5, 20.)
            for f in [.002, 1, 87]:
                target = quad(lambda x: model.loading(x)/x, 0, f, epsabs=1e-11)[0]
                self.assertAlmostEqual(model.spreading_pressure(f), target, delta=1e-9)
        c = fit_pure("interpolated", [.1, .5, 3.], [.2, .3, .6])
        self.assertAlmostEqual(c.spreading_pressure(.07), .14)
        grid = [0., .1, .5, 1.6]
        expected = sum(quad(lambda x: c.loading(x)/x, l, h)[0] for l, h in zip(grid, grid[1:]))
        self.assertAlmostEqual(c.spreading_pressure(1.6), expected)
        with self.assertRaises(ValueError):
            c.loading(3.1)

    def test_replicates_and_invalid_measurements(self):
        repeated = fit_pure("tabulated", [0, .1, .1, 1.], [0, .1, .1, .8])
        self.assertEqual(len(repeated.knots_f), 3)
        bad = [("dsl", [1, 2, 3], [1, 1.5, 2]), ("langmuir", [0, 1, 2], [.1, 1, 2]),
               ("interpolated", [.1, .1, 1], [.1, .2, .9]),
               ("interpolated", [.1, 1], [1, .9]),
               ("langmuir", [.1, 1], [0, 0]), ("langmuir", [.1, 1], [1, np.nan])]
        for kind, f, q in bad:
            with self.subTest(kind=kind, q=q), self.assertRaises(ValueError):
                fit_pure(kind, f, q)


class BinaryTests(unittest.TestCase):
    def test_iast_common_saturation_reduces_to_extended_langmuir(self):
        a = FittedPure("langmuir", (3., 5.), .0001, 100.)
        b = FittedPure("langmuir", (3., .7), .0001, 100.)
        for fa, fb in [(.1, .9), (.8, .02), (25, 1), (1e-14, 1.)]:
            qa, qb, _ = predict("iast", (a,b), (fa,fb))
            d = 1+5*fa+.7*fb
            np.testing.assert_allclose((qa,qb),(3*5*fa/d,3*.7*fb/d),rtol=1e-11)

    def test_binary_reference_fugacities_not_partial_pressures_control_flag(self):
        a = FittedPure("langmuir", (1., 10.), .001, 1.)
        b = FittedPure("langmuir", (1., .1), .001, 1.)
        qa, qb, outside = predict("iast", (a,b), (.2,.2))
        self.assertTrue(outside)  # f_B*=20.2 bar although f_B=0.2 bar
        self.assertGreater(qa, qb)
        q2 = predict("iast", (b,a), (.2,.2))
        np.testing.assert_allclose((qa,qb),q2[1::-1])
        self.assertTrue(q2[2])

    def test_identical_adsorbates_and_finite_tabulation(self):
        f = [.01,.1,1.]
        a = fit_pure("interpolated", f, [.03,.20,.65])
        for y in [.001,.25,.93]:
            q = predict("iast", (a,a), (.5*y,.5*(1-y)))
            np.testing.assert_allclose(q[:2],np.array([y,1-y])*a.loading(.5))
            self.assertFalse(q[2])
        self.assertTrue(predict("iast",(a,a),(.001,.001))[2])
        # Exactly on the shared upper bound, the interval in x collapses to a point.
        q = predict("iast", (a,a), (.3,.7))
        np.testing.assert_allclose(q[:2], [.3*.65,.7*.65])
        q = predict("iast", (a,a), (.4,.7))
        self.assertTrue(q[2] and all(math.isnan(v) for v in q[:2]))
        q = predict("iast", (a,a), (1.01,0))
        self.assertTrue(q[2] and all(math.isnan(v) for v in q[:2]))

    def test_edsl_uses_component_specific_capacities_and_pairs(self):
        a = FittedPure("dsl", (1.,10.,3.,1.), .01,10.)
        b = FittedPure("dsl", (5.,.2,2.,4.), .01,10.)  # input order deliberately reversed
        self.assertEqual(b.parameters, (2.,4.,5.,.2))
        fa, fb = .15, .65
        for route,bt in [("edsl_aligned",[(2,4),(5,.2)]), ("edsl_crossed",[(5,.2),(2,4)])]:
            exp_a = exp_b = 0
            for (qa,ba),(qb,bb) in zip([(1,10),(3,1)],bt):
                denom = 1+ba*fa+bb*fb
                exp_a += qa*ba*fa/denom
                exp_b += qb*bb*fb/denom
            obs = predict(route,(a,b),(fa,fb))
            np.testing.assert_allclose(obs[:2], [exp_a,exp_b])
            self.assertFalse(obs[2])
            np.testing.assert_allclose(predict(route,(b,a),(fb,fa))[:2],obs[1::-1])
            np.testing.assert_allclose(predict(route,(a,b),(0,fb))[:2], [0,b.loading(fb)])
            self.assertEqual(predict(route,(a,b),(0,0)),(0.,0.,False))

    def test_toth_iast_same_species_and_zero_fugacity_limit(self):
        a = FittedPure("toth", (2., .45, .75), .001, 10.)
        b = FittedPure("langmuir", (1., 2.), .01, 30.)
        q = predict("iast", (a,a), (.17,.4))
        np.testing.assert_allclose(q[:2], np.array([.17,.4])/.57*a.loading(.57),rtol=1.e-11)
        q = predict("iast", (a,b), (.4,0.))
        np.testing.assert_allclose(q[:2],[a.loading(.4),0.])
        self.assertFalse(q[2])
        for bad in [(-1,.2), (np.inf,0)]:
            with self.assertRaises(ValueError):
                predict("iast",(a,b),bad)
        with self.assertRaises(ValueError):
            predict("edsl_crossed",(a,b),(.1,.2))


if __name__ == "__main__":
    unittest.main()
