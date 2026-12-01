import unittest

import numpy as np

from mixture_isotherms.adsorbed_solution.activity import CHEN, RAST, train
from mixture_isotherms.core._solution import DampedWilsonRAST, PureIsotherm


class ActivityRoutes(unittest.TestCase):
    def setUp(self):
        self.f = np.geomspace(0.02, 20, 10)
        self.k = np.array([1.3, 0.4])
        self.capacity = 2.2
        self.pure = [(self.f, self.capacity*k*self.f/(1+k*self.f)) for k in self.k]
        self.cal_f = np.array([[0.1, 0.1], [0.4, 0.6], [0.8, 0.2], [2.0, 1.0]])
        self.cal_q = self.exact(self.cal_f)

    def exact(self, f):
        weights = f * self.k
        return self.capacity*weights/(1+weights.sum(axis=-1, keepdims=True))

    def test_ideal_limit(self):
        for name in sorted(set(RAST) | CHEN | {"IAST_tL", "aNRTL_tL_predictive"}):
            with self.subTest(name=name):
                model = train(name, self.pure, (self.cal_f, self.cal_q), area_ratios=(1, 1))
                for f in ([0, 0], [0.5, 0], [0, 0.7], [0.8, 0.45]):
                    q1, q2, extra = model(f)
                    np.testing.assert_allclose([q1, q2], self.exact(np.asarray(f)), atol=2e-5)
                    self.assertFalse(extra)
                self.assertTrue(model([35, 0])[-1])

    def test_required_external_data(self):
        with self.assertRaisesRegex(ValueError, "area"):
            train("Chen_gL_predictive", self.pure)
        with self.assertRaisesRegex(ValueError, "binary"):
            train("RAST_T", self.pure)

    def test_nonideal_wilson_calibration_predicts_held_out_loading(self):
        pure = [PureIsotherm("L", [self.capacity, k]) for k in self.k]
        reference = DampedWilsonRAST(pure, [0.35, 1.5, 0.85])
        training_f = np.vstack([self.cal_f, [[1.7, 0.15], [0.5, 2.3]]])
        training_q = np.array([reference(f) for f in training_f])
        model = train("RAST_T", self.pure, (training_f, training_q))
        f = np.array([1.25, 0.35])
        self.assertGreater(np.max(abs(reference(f) - self.exact(f))), 1e-3)
        np.testing.assert_allclose(model(f)[:2], reference(f), atol=1e-4)


if __name__ == "__main__":
    unittest.main()
