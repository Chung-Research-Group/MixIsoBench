"""Analytical and synthetic checks for all four vacancy-solution models."""
import unittest

import numpy as np

from mixture_isotherms.lattice.vacancy import IDS, VacancyPrediction, train


class VacancyTests(unittest.TestCase):
    ranges = ((.01, 12.), (.02, 10.))

    def test_equal_capacity_ideal_solution_and_pure_limits(self):
        for workflow in sorted(IDS):
            neutral = (1., 1.) if "Wilson" in workflow else (1.,)
            model = VacancyPrediction(workflow, ((3., 2., *neutral), (3., .7, *neutral)),
                                      self.ranges)
            for p in [(0., 0.), (0., .2), (2., 0.), (.31, 2.1), (1e-12, 1e-12)]:
                expected = np.array([2., .7]) * p
                expected /= 1 + expected.sum() / 3.
                result = model(p)
                np.testing.assert_allclose(result[:2], expected, rtol=2e-11, atol=1e-24)
                self.assertEqual(result[2], p[0] == 1e-12)
            self.assertTrue(model((.001, 1))[2])
            self.assertTrue(model((20., 0))[2])
            self.assertFalse(model((0., 10.))[2])

    def test_nonideal_component_fugacities_from_direct_activity_formula(self):
        # Start from a known liquid-like surface composition including vacancies.
        # Compute its fugacities independently, then recover the component loadings.
        X = np.array([.17, .31, .52])
        Xinf = np.array([0., 0., 1.])
        for workflow in sorted(IDS):
            if "Wilson" in workflow:
                L = np.array([[1, 1, .65], [1, 1, 1.8], [.78, 1.25, 1.]])
                def activity(x):
                    d = L @ x
                    return np.exp(1 - np.log(d) - (x / d) @ L)
                interaction = [(.65, .78), (1.8, 1.25)]
            else:
                size = np.array([1.9, .74, 1.])
                def activity(x):
                    ratio = size / (x @ size)
                    return ratio * np.exp(1 - ratio)
                interaction = [(1.9,), (.74,)]
            cap = np.array([3., 3. if workflow.endswith("_shared") else 1.7])
            h = np.array([1.2, .8])
            params = tuple((cap[i], h[i], *interaction[i]) for i in range(2))
            model = VacancyPrediction(workflow, params, self.ranges)
            theta = X[:2].sum()
            qm = X[:2] @ cap / theta
            g = activity(X)
            powers = (cap - qm) / (qm * theta) - 1
            f = cap / h * g[:2] * X[:2] / activity(Xinf)[:2] * (g[-1] * X[-1])**powers
            np.testing.assert_allclose(model(f)[:2], qm * X[:2], rtol=1e-9)
            # A vanishing partial fugacity must give the other component's pure uptake.
            np.testing.assert_allclose(model([1e-15, .3])[1], model([0., .3])[1], rtol=1e-11)

    def test_fit_synthetic_pure_isotherms(self):
        # The neutral shared-capacity case provides an independent analytical fit test.
        # Distinct gas sampling ranges and a zero point exercise experimental input handling.
        p = [np.r_[0., np.geomspace(.03, 20., 12)], np.geomspace(.04, 28., 13)]
        h = [3., 1.2]
        data = [(f, k * f / (1 + k * f / 2.)) for f, k in zip(p, h)]
        for workflow in sorted(IDS):
            with self.subTest(workflow=workflow):
                model = train(workflow, data)
                for i, (f, q) in enumerate(data):
                    np.testing.assert_allclose(model.pure_loading(i, f), q, atol=2e-5)
                if workflow.endswith("_shared"):
                    self.assertEqual(model.parameters[0][0], model.parameters[1][0])
                self.assertEqual(model.fit_ranges_bar[0], (.03, 20.))

    def test_invalid_inputs(self):
        route = "VST_FH_shared"
        small = (([.1, 1.], [.1, .5]),) * 2
        with self.assertRaisesRegex(ValueError, "distinct"):
            train(route, small)
        with self.assertRaisesRegex(ValueError, "unary"):
            train(route, small, calibration=[(.1, .2)])
        with self.assertRaisesRegex(ValueError, "identical"):
            VacancyPrediction(route, ((1., .6, 1.), (2., .6, 1.)), self.ranges)
        model = VacancyPrediction(route, ((1., .6, 1.), (1., .6, 1.)), self.ranges)
        for bad in [(-1., .1), (np.nan, 0.), (1.,)]:
            with self.assertRaises(ValueError):
                model(bad)


if __name__ == "__main__":
    unittest.main()
