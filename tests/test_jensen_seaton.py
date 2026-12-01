import math
import unittest

import numpy as np
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.jensen_seaton import JensenSeaton, fit_jensen_seaton, train


class JensenSeatonTests(unittest.TestCase):
    def test_published_refrigerant_selectivities(self):
        from mixture_isotherms.core._solution import IASTModel
        # Yancey et al., Tables S5/S6. Convert MPa^-1 to bar^-1.
        model = IASTModel([JensenSeaton(6908.8, 2.81, .0078, .49),
                           JensenSeaton(6732., 5.42, .0073, .41)])
        y = np.array([.05, .15, .25, .35, .45, .50, .60, .75, .85, .95])
        published = [13.44, 12.80, 11.97, 11.14, 10.24, 9.79, 8.84, 7.42, 6.49, 5.61]
        loadings = np.array([model([v, 1-v]) for v in y])
        calculated = loadings[:, 1] / loadings[:, 0] * y / (1-y)
        np.testing.assert_allclose(calculated, published, rtol=0., atol=.18)

    def test_closed_form_spreading_for_unit_exponent_including_compression(self):
        henry, capacity, k = 4.2, 3.1, .031
        pure = JensenSeaton(henry, capacity, k, 1.)
        b = k + henry / capacity
        for f in (1e-15, .1, 3., 1e3, 1e8):
            q = henry*f*(1+k*f)/(1+b*f)
            psi = henry*((k/b)*f + (1-k/b)*math.log1p(b*f)/b)
            n, _, spreading = pure.evaluate_log(math.log(f))
            np.testing.assert_allclose((n, spreading), (q, psi), rtol=2e-10)
        self.assertEqual(pure.evaluate_log(-math.inf), (0., 0., 0.))
        self.assertEqual(pure.loading(0.), 0.)

    def test_fractional_exponent_against_direct_fugacity_quadrature(self):
        henry, capacity, k, exponent = 2.6, 1.8, .12, .73
        pure = JensenSeaton(henry, capacity, k, exponent)

        def q_over_f(f):
            return henry / (1+(henry*f/(capacity*(1+k*f)))**exponent)**(1/exponent)

        for f in (.03, .9, 26.):
            q, slope, psi = pure.evaluate_log(math.log(f))
            h = 1e-5
            lo, hi = f*math.exp(-h), f*math.exp(h)
            numeric_slope = (hi*q_over_f(hi)-lo*q_over_f(lo))/(2*h)
            exact_psi = quad(q_over_f, 0., f, epsabs=1e-11, epsrel=1e-11)[0]
            np.testing.assert_allclose((q, slope, psi), (f*q_over_f(f), numeric_slope, exact_psi),
                                       rtol=2e-9)

    def test_reduces_to_toth_and_langmuir_with_zero_compressibility(self):
        for c in (.64, 1.):
            js = JensenSeaton(2.8, 3.5, 0., c)
            toth = PureIsotherm("T", [3.5, .8, c])
            for f in (1e-10, .12, 4., 80.):
                np.testing.assert_allclose(js.evaluate_log(math.log(f)), toth.evaluate_log(math.log(f)),
                                           rtol=2e-10)

    def test_fit_and_iast_reference_fugacity_flag(self):
        f = np.geomspace(.004, 15., 25)
        pure = JensenSeaton(4., 3., .09, .72)
        fit = fit_jensen_seaton(f[::-1], pure.loading(f[::-1]))
        np.testing.assert_allclose((fit.henry, fit.capacity, fit.compressibility, fit.exponent),
                                   (4., 3., .09, .72), rtol=2e-5)
        predict = train([(f, pure.loading(f))] * 2)
        for fa, fb, outside in ((.8, .2, False), (12., 9., True), (0., 0., False), (.8, 0., False)):
            qa, qb, flag = predict((fa, fb))
            p = fa + fb
            expected = np.array([fa, fb])*pure.loading(p)/p if p else np.zeros(2)
            np.testing.assert_allclose((qa, qb), expected, rtol=2e-7, atol=1e-12)
            self.assertEqual(flag, outside)

    def test_iast_reciprocity_for_different_species(self):
        model = IASTModel([JensenSeaton(3., 4., .02, .65), JensenSeaton(.7, 1.8, .09, 1.5)])
        f, step = np.array([1.2, .7]), 1e-5
        numeric = np.column_stack([(model(f*np.exp(e))-model(f*np.exp(-e)))/(2*step)
                                   for e in step*np.eye(2)])
        np.testing.assert_allclose(numeric, numeric.T, rtol=3e-8)
        np.testing.assert_allclose(model.jac(f), numeric, rtol=3e-8)

    def test_invalid_data_and_parameters(self):
        for params in ((1., 1., -1., 1.), (1., 0., 0., 1.), (1., 1., .1, math.nan)):
            with self.assertRaises(ValueError):
                JensenSeaton(*params)
        for f, q in (([1, 2, 3], [1, 1, 1]), ([0, 1, 2, 3, 4], [1, 1, 1, 1, 1])):
            with self.assertRaises(ValueError):
                fit_jensen_seaton(f, q)
