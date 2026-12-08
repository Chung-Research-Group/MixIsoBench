import unittest
from unittest.mock import patch

import numpy as np
from scipy.optimize import OptimizeResult

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.yancey_nrtl import DampedNRTLRAST, fit_parameters, train


class ModifiedNRTLTests(unittest.TestCase):
    def setUp(self):
        # Yancey et al., 10.1021/acs.langmuir.2c01491, SI Tables S5 and S7.
        # Component 1 is HFC-125. Multiplication by 0.1 converts 1/MPa to 1/bar.
        self.pure = [PureIsotherm("DSL", [.751, .0597, 2.70, 91.8]),
                     PureIsotherm("DSL", [1.24, .569, 4.39, 105.5])]
        self.model = DampedNRTLRAST(self.pure, [-7.87, 4.47, .00137], alpha=.200)

    def test_published_compositions_and_reduced_spreading_pressures(self):
        # Table 3: modified NRTL predictions at three measured gas compositions.
        for y, x, psi in [(0.25, .033, 19.86), (0.50, .086, 18.29), (0.75, .219, 16.01)]:
            state = self.model.state([y, 1-y])
            self.assertAlmostEqual(state["x"][0], x, delta=.0006)
            self.assertAlmostEqual(state["psi"], psi, delta=.005)
        np.testing.assert_allclose(self.model([0, 1]), [0., 4.80], atol=.005)
        np.testing.assert_allclose(self.model([1, 0]), [2.71, 0.], atol=.005)

    def test_published_loading_difference_and_independent_gradient(self):
        # Printed parameter sets recover Table 3, but Eq. 37 yields slightly
        # different component loadings than Table 4. Bound the discrepancy;
        # independently verify the defining transformation n_i = d psi/d ln f_i.
        table4 = np.array([[.156, 4.52], [.386, 4.12], [.901, 3.21]])
        predictions = []
        h = 1.e-5
        for y in (.25, .5, .75):
            f = np.array([y, 1-y])
            state = self.model.state(f)
            numeric = [(self.model.potential(f*np.exp(h*e)) -
                        self.model.potential(f*np.exp(-h*e))) / (2*h) for e in np.eye(2)]
            np.testing.assert_allclose(state["n"], numeric, rtol=2.e-8, atol=1.e-8)
            numeric_jac = np.column_stack([
                (self.model(f*np.exp(h*e)) - self.model(f*np.exp(-h*e))) / (2*h)
                for e in np.eye(2)])
            np.testing.assert_allclose(state["J"], numeric_jac, rtol=2.e-7, atol=1.e-8)
            predictions.append(state["n"])
        np.testing.assert_array_less(np.max(abs(np.asarray(predictions)-table4), axis=0),
                                     [.021, .060])

    def test_ideal_and_swap_limits(self):
        ideal = IASTModel(self.pure)
        # Both taus equal to one is the ideal condition for Wilson lambdas,
        # but it is a nonideal state for NRTL.
        f = [.47, .53]
        for params in ([0, 0, 1], [1, 1, 0]):
            np.testing.assert_allclose(DampedNRTLRAST(self.pure, params)(f), ideal(f))
        self.assertGreater(np.max(abs(DampedNRTLRAST(self.pure, [1, 1, .01])(f) - ideal(f))), 1.e-3)
        reverse = DampedNRTLRAST(self.pure[::-1], [4.47, -7.87, .00137])
        np.testing.assert_allclose(reverse(f[::-1])[::-1], self.model(f), rtol=1.e-10)

    def test_missing_calibration_and_direct_loading_fit(self):
        with self.assertRaisesRegex(ValueError, "binary"):
            fit_parameters(self.pure, None)
        f = np.geomspace(.02, 20., 12)
        data = [(f, [p.loading(value) for value in f]) for p in self.pure]
        fcal = np.array([[.1,.5],[.75,.1],[.2,1.1],[1.3,.8]])
        qcal = np.array([IASTModel(self.pure)(point) for point in fcal])
        predict = train(data, (fcal, qcal))
        np.testing.assert_allclose(predict([.3, .6])[:2], IASTModel(self.pure)([.3, .6]),
                                   atol=2.e-6)
        self.assertTrue(predict([25., 0])[-1])

    def test_fit_keeps_lowest_cost_start_that_reached_evaluation_limit(self):
        # Keeping only converged starts discarded a better start that stopped at the evaluation
        # limit, so rounding differences decided which solution was returned.
        fcal = np.array([[.1, .5], [.75, .1], [.2, 1.1], [1.3, .8]])
        qcal = np.array([self.model(point) for point in fcal])
        stopped = np.array([-7.5, 4.2, -.4])

        def fake_least_squares(residual, initial, **options):
            if tuple(initial) == (-3., 1., -1.):
                return OptimizeResult(x=stopped, cost=.46, fun=np.zeros(qcal.size), status=0,
                                      success=False, nfev=options["max_nfev"])
            return OptimizeResult(x=np.asarray(initial, dtype=float), cost=.51, fun=np.zeros(qcal.size),
                                  status=2, success=True, nfev=20)

        with patch("mixture_isotherms.adsorbed_solution.yancey_nrtl.least_squares", fake_least_squares):
            model = fit_parameters(self.pure, (fcal, qcal))
        np.testing.assert_array_equal(model.parameters[:2], stopped[:2])
