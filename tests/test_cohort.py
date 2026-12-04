import unittest

import numpy as np

from mixture_isotherms.langmuir.cohort import IDS, TrainedModel, train
from mixture_isotherms.core._cohort_equations import evaluate, multisite_pure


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
        self.assertEqual(len(IDS),30)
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
        with self.assertRaisesRegex(ValueError,"diverge"):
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


class SameSiteTests(unittest.TestCase):
    """Two sites with the same affinity are one site (models.SAME_SITE, docs/models/site-models.md)."""

    def setUp(self):
        self.f = np.geomspace(.01, 1.1, 40)
        # Gas 1 has two distinct sites. Gas 2 is nearly linear: one Langmuir term with b f_max = 0.03.
        self.pure = [(self.f, 2.5*30*self.f/(1+30*self.f) + 0.6*self.f),
                     (self.f, 10.*0.0245*self.f/(1+0.0245*self.f))]

    def test_identical_sites_get_equal_capacities(self):
        from mixture_isotherms.core.models import fit_pure
        q1, b1, q2, b2 = fit_pure("dsl", *self.pure[1]).parameters
        self.assertEqual((q1, b1), (q2, b2))
        np.testing.assert_allclose(q1 + q2, 10., rtol=1e-3)
        # A fit with two distinguishable sites is not changed.
        p = fit_pure("dsl", *self.pure[0]).parameters
        self.assertGreater(p[1] / p[3], 10.)

    def test_pairing_does_not_change_the_loading_of_a_gas_with_identical_sites(self):
        from mixture_isotherms.core.models import fit_pure, predict
        fits = [fit_pure("dsl", f, q) for f, q in self.pure]
        for state in ((.2, .8), (.5, .5), (.9, .1)):
            np.testing.assert_allclose(predict("edsl_aligned", fits, state)[:2],
                                       predict("edsl_crossed", fits, state)[:2], rtol=1e-9)
        for kind in ("DBET_free", "SIAST_DSL", "SEI_DSL"):
            aligned, crossed = train(kind + "_aligned", self.pure), train(kind + "_crossed", self.pure)
            for state in ((.2, .8), (.5, .5), (.9, .1)):
                np.testing.assert_allclose(aligned(state)[:2], crossed(state)[:2], rtol=1e-9, err_msg=kind)


class SequentialTests(unittest.TestCase):
    """DSL_sequential_*: the procedure of Nguyen et al. (2022), https://doi.org/10.1016/j.cej.2022.136263."""

    R, T = 8.314462618, 295.15

    def affinity(self, b0, du):
        # Tables 1 and 3 of the source give b in m3/mol for the concentration c = f/(R T); this is b in 1/bar.
        return b0*np.exp(-du/(self.R*self.T))*1e5/(self.R*self.T)

    def setUp(self):
        self.co2 = np.array([2.387, self.affinity(5.519e-7, -35.06e3), 3.2711, self.affinity(5.187e-8, -28.95e3)])
        self.b_n2 = self.affinity(8.139e-7, -17.96e3)
        f1, f2 = np.geomspace(.001, 6., 40), np.geomspace(.01, 1.2, 20)
        total = self.co2[0] + self.co2[2]
        self.pure = [(f1, self.co2[0]*self.co2[1]*f1/(1+self.co2[1]*f1) + self.co2[2]*self.co2[3]*f1/(1+self.co2[3]*f1)),
                     (f2, total*self.b_n2*f2/(1+self.b_n2*f2))]

    def test_recovers_the_published_parameters_and_the_ees_loadings(self):
        fitted = train("DSL_sequential_EES", self.pure)
        np.testing.assert_allclose(fitted.parameters[0], self.co2, rtol=2e-3)
        np.testing.assert_allclose(fitted.parameters[1], [self.co2[0], self.b_n2, self.co2[2], self.b_n2], rtol=2e-3)
        qb, b, qd, d = self.co2
        for y in (.05, .15, .5, .8):
            f1, f2 = .97*y, .97*(1-y)
            db, dd = 1 + b*f1 + self.b_n2*f2, 1 + d*f1 + self.b_n2*f2
            expected = (qb*b*f1/db + qd*d*f1/dd, qb*self.b_n2*f2/db + qd*self.b_n2*f2/dd)
            np.testing.assert_allclose(fitted((f1, f2))[:2], expected, rtol=2e-3)

    def test_pp_and_pn_put_the_total_capacity_on_one_site(self):
        for scheme, site in (("PP", 0), ("PN", 2)):
            p = train("DSL_sequential_" + scheme, self.pure).parameters
            self.assertEqual(p[1, 2 - site], 0.)
            self.assertEqual(p[1, 3 - site], 0.)
            np.testing.assert_allclose(p[1, site], p[0, 0] + p[0, 2])
            np.testing.assert_allclose(p[1, site + 1], self.b_n2, rtol=2e-3)

    def test_the_stronger_gas_gives_the_sites_in_either_order(self):
        forward = train("DSL_sequential_EES", self.pure)
        swapped = train("DSL_sequential_EES", self.pure[::-1])
        np.testing.assert_allclose(swapped.parameters, forward.parameters[::-1])
        np.testing.assert_allclose(swapped((.8, .1))[:2], forward((.1, .8))[:2][::-1])
