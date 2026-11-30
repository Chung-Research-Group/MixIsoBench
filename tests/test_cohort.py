import unittest

import numpy as np

from mixture_isotherms.cohort import IDS, TrainedModel, train
from mixture_isotherms._cohort_equations import evaluate, multisite_pure


class CohortTests(unittest.TestCase):
    def setUp(self):
        self.windows = np.array([[.01, 5.], [.01, 5.]])
        self.f = np.array([.3, .8])
        self.q, self.b = 2., np.array([1.7, .4])

    def test_classical_langmuir_limit(self):
        expected = self.q*self.b*self.f/(1+self.b@self.f)
        pars = np.column_stack(([self.q,self.q],self.b))
        for name in ["EL_common","LV2","dsEL_P1","dsEL_P2","dsEL_arithmetic","dsEL_geometric",
                     "Toth_consistent","LRC_consistent","IAST_S","BET_common","multisite_Langmuir"]:
            with self.subTest(name=name):
                if name == "multisite_Langmuir":
                    p = np.r_[self.q,1.,1.,self.b]
                elif name in {"Toth_consistent", "LRC_consistent", "IAST_S"}:
                    p = np.column_stack((pars,[1.,1.]))
                elif name == "BET_common":
                    p = np.column_stack((pars,[0.,0.]))
                else:
                    p = pars
                got, _ = evaluate(name,p,self.f,self.windows)
                np.testing.assert_allclose(got,expected,rtol=2e-11)

    def test_alignment_changes_binary_but_preserves_unary_curves(self):
        pars = np.array([[1.3,2.5,2.,.15],[.4,1.1,1.8,.12]])
        families = ["DSL_common", "DBET_free", "SEI_DSL", "SIAST_DSL"]
        for name in families:
            with self.subTest(name=name):
                p = pars
                if name=="DBET_free":
                    p = np.column_stack((pars[:,:2],[.02,.015],pars[:,2:],[.013,.009]))
                a, c = [TrainedModel(name+ordering,p,self.windows) for ordering in ("_aligned","_crossed")]
                self.assertGreater(np.linalg.norm(np.array(a(self.f)[:2])-c(self.f)[:2]),.01)
                for f in ([0.,0.],[0.,1.],[1.,0.]):
                    np.testing.assert_allclose(a(f)[:2],c(f)[:2],atol=1e-13)

    def test_fit_all_routes_on_synthetic_heterogeneous_isotherms(self):
        f = np.geomspace(.005,8.,16)
        pure = [(f,1.3*2*f/(1+2*f)+.9*.12*f/(1+.12*f)),
                (f,.8*.8*f/(1+.8*f)+1.4*.04*f/(1+.04*f))]
        self.assertEqual(len(IDS),27)
        for name in sorted(IDS):
            with self.subTest(name=name):
                fitted = train(name,pure)
                q1,q2,_ = fitted(self.f)
                self.assertGreater(min(q1,q2),0.)
                self.assertEqual(fitted((0.,0.)),(0.,0.,False))
                self.assertEqual(fitted((0.,.3))[0],0.)
                self.assertEqual(fitted((.3,0.))[1],0.)
                self.assertTrue(fitted((.0002,0))[2])
                p = fitted.parameters
                if name in {"EL_common","BET_common","Toth_consistent"}:
                    self.assertEqual(p[0,0],p[1,0])
                if name=="LRC_consistent":
                    self.assertAlmostEqual(p[0,0]/p[0,2],p[1,0]/p[1,2])
                if name.startswith("Toth_"):
                    self.assertEqual(p[0,2],p[1,2])
                if name.endswith("_EES"):
                    width = p.shape[1]//2
                    self.assertEqual(p[1,1],p[1,width+1])
                    if width==3:
                        self.assertEqual(p[1,2],0.)
                        self.assertEqual(p[1,5],0.)
                if name.startswith(("DSL_common","DBET_common")):
                    cap = p[:,::p.shape[1]//2]
                    np.testing.assert_allclose(cap[0],cap[1,::-1] if name.endswith("crossed") else cap[1])

    def test_domain_and_nonphysical_states(self):
        with self.assertRaisesRegex(ValueError,"pole"):
            evaluate("BET_common",np.array([[2.,2.,.5],[2.,1.,.3]]),np.array([2.,1.]),self.windows)
        lv = TrainedModel("LV2",np.array([[.01,1.],[5.,1.]]),self.windows)
        with self.assertRaisesRegex(ValueError,"negative"):
            lv((1.,2.))
        with self.assertRaisesRegex(ValueError,"nonnegative"):
            lv((-.01,.2))
        with self.assertRaisesRegex(ValueError,"distinct"):
            train("DBET_free_crossed", [([.1,1.],[.2,.3])]*2)
        for a in (1.,2.5,10.):
            test_f = np.geomspace(.0001,5,15)
            val = multisite_pure(test_f,2.,a,.3)
            theta = a*val/2.
            np.testing.assert_allclose(theta,a*.3*test_f*(1-theta)**a,rtol=1e-11)
