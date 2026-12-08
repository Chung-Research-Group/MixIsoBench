"""Multistart fits keep the lowest-cost start, also when it stops at the evaluation limit.

Keeping only converged starts discarded the best start, or failed the fit when every start reached the
limit. Each test runs a fit twice with the same fake optimizer results: once with every start converged
and once with every start stopped at its limit. Both runs must give the same fit.
"""
import unittest
from unittest.mock import patch

import numpy as np
from scipy.optimize import OptimizeResult

from mixture_isotherms.adsorbed_solution.activity import _best_fit
from mixture_isotherms.adsorbed_solution.sochard import fit_model
from mixture_isotherms.core._cohort_fit import _solve
from mixture_isotherms.core._solution import PureIsotherm
from mixture_isotherms.lattice.vacancy import train as train_vacancy


def fake_least_squares(status):
    """Return each start unchanged; the third start has the lowest cost."""
    calls = []

    def fake(fun, x0, *args, **kwargs):
        size = 1e-6 * (1 + abs(len(calls) - 2))
        calls.append(None)
        residual = np.full(3, size)
        return OptimizeResult(x=np.asarray(x0, dtype=float), fun=residual, cost=.5 * residual @ residual,
                              status=status, success=status > 0, nfev=kwargs.get("max_nfev") or 1)
    return fake


def converged_and_stopped(target, run):
    results = []
    for status in (2, 0):   # 2: converged (ftol); 0: stopped at max_nfev
        with patch(target, fake_least_squares(status)):
            results.append(run())
    return results


class LowestCostStartTests(unittest.TestCase):
    def test_cohort_fit(self):
        converged, stopped = converged_and_stopped(
            "mixture_isotherms.core._cohort_fit.least_squares",
            lambda: _solve(lambda p: np.zeros(3), [2., 1.], "qb", 1., [[1., 3.]]))
        np.testing.assert_array_equal(stopped, converged)

    def test_activity_model_fit(self):
        starts = [[0., 0.], [1., -1.], [-1., 1.], [2., 2.]]
        converged, stopped = converged_and_stopped(
            "mixture_isotherms.adsorbed_solution.activity.least_squares",
            lambda: _best_fit(lambda v: np.zeros(3), starts, [[-5., -5.], [5., 5.]]))
        np.testing.assert_array_equal(stopped, converged)
        np.testing.assert_array_equal(converged, starts[2])

    def test_sochard_nrtl_fit(self):
        pure = [PureIsotherm("L", [3., 2.]), PureIsotherm("L", [2., .8])]
        f = np.array([[.05, .4], [.2, .2], [.5, .1], [.1, 1.], [.8, .6]])
        q = np.array([[.2, .5], [.6, .2], [1.1, .1], [.2, .9], [1.0, .4]])
        converged, stopped = converged_and_stopped(
            "mixture_isotherms.adsorbed_solution.sochard.least_squares",
            lambda: fit_model("RAST_T_Sochard_NRTL", pure, (f, q)))
        np.testing.assert_array_equal(stopped([.3, .3]), converged([.3, .3]))

    def test_vacancy_fit(self):
        p = np.geomspace(.03, 20., 12)
        data = [(p, k * p / (1 + k * p / 2.)) for k in (3., 1.2)]
        converged, stopped = converged_and_stopped(
            "mixture_isotherms.lattice.vacancy.least_squares", lambda: train_vacancy("VST_FH_original", data))
        self.assertEqual(stopped.parameters, converged.parameters)


if __name__ == "__main__":
    unittest.main()
