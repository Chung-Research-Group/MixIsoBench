import math
import unittest

import numpy as np
from scipy.optimize import brentq

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.thermodynamic_langmuir._thermodynamic_langmuir import ThermodynamicLangmuir
from mixture_isotherms.adsorbed_solution.rast_reference import ABCRAST, Margules3RAST, SPDaNRTLRAST, VanLaarRAST, fit_model


class TestLiteratureRAST(unittest.TestCase):
    def setUp(self):
        self.pure = [PureIsotherm("L", [2.5, 2.]), PureIsotherm("L", [1.4, .5])]
        self.models = [ABCRAST(self.pure, -1.2, .8), SPDaNRTLRAST(self.pure, -2.4, 2.),
                       VanLaarRAST(self.pure, -.7, -1.4, .4), Margules3RAST(self.pure, -.7, -1.4, .4)]

    def test_gibbs_adsorption_and_reciprocity(self):
        # Independently differentiate the equilibrium grand potential and the
        # component loadings. This catches omitted derivatives of activities
        # with respect to spreading pressure in the total loading.
        for model in self.models:
            for f in (np.array([.25, .8]), np.array([1.3, .5])):
                s = model.state(f)
                steps = np.eye(2)*1e-5
                numeric_n = [(model.potential(f*np.exp(d))-model.potential(f*np.exp(-d)))/2e-5
                             for d in steps]
                numeric_j = np.column_stack([(model(f*np.exp(d))-model(f*np.exp(-d)))/2e-5
                                             for d in steps])
                with self.subTest(model=type(model).__name__, f=f):
                    np.testing.assert_allclose(numeric_n, s["n"], rtol=5.e-8)
                    np.testing.assert_allclose(numeric_j, s["J"], rtol=2.e-6)
                    np.testing.assert_allclose(s["J"], s["J"].T, atol=1.e-13)
                    self.assertGreater(abs(s["inverse_total_loading_excess_term"]), 1.e-5)

    def test_pure_and_ideal_limits(self):
        for model in self.models:
            for f in ([0, 0], [.4, 0], [0, 1.4]):
                q = [p.loading(v) for p, v in zip(self.pure, f)]
                np.testing.assert_allclose(model(f), q, atol=1.e-12)
            np.testing.assert_allclose(model.state([1.e-10, 2.e-10])["log_gamma"], 0., atol=1.e-9)
        f = [.55, .8]
        for model in (ABCRAST(self.pure, 0., .2), SPDaNRTLRAST(self.pure, 0., 2.2),
                      VanLaarRAST(self.pure, 0., 0., .2), Margules3RAST(self.pure, 0., 0., .2)):
            np.testing.assert_allclose(model(f), IASTModel(self.pure)(f), atol=1.e-12)
        np.testing.assert_allclose(VanLaarRAST(self.pure, -.8, -.8, .23)(f),
                                   ABCRAST(self.pure, -.8, .23)(f), atol=1.e-12)
        np.testing.assert_allclose(Margules3RAST(self.pure, -.8, -.8, .23)(f),
                                   ABCRAST(self.pure, -.8, .23)(f), atol=1.e-12)
        with self.assertRaises(ValueError):
            VanLaarRAST(self.pure, -.5, .4, .1)
        with self.assertRaises(ValueError):
            SPDaNRTLRAST(self.pure, -1, None)

    def test_published_13x_azeotrope(self):
        # Luberti et al. Tables 2–3, Figs. 7–8, doi:10.1007/s10450-021-00324-w.
        # Tables give affinities in 1/kPa. Multiply by 100 for 1/bar.
        pure = [PureIsotherm("DSL", [.7336, 228.51, 2.1795, 12.98]),
                PureIsotherm("DSL", [1.9897, 62.95, 2.6039, 2.99])]
        model = VanLaarRAST(pure, -2.204, -.514, .221)

        def state(y):
            return model.state([1.378*y, 1.378*(1-y)])

        y_az = brentq(lambda y: state(y)["x"][0]-y, .02, .2)
        self.assertAlmostEqual(y_az, .10, delta=.005)
        self.assertAlmostEqual(state(y_az)["psi"], 13.4, delta=.05)
        for y in (0, 1.e-9):
            self.assertAlmostEqual(math.exp(state(y)["log_gamma"][0]), .12, delta=.005)
        # At fixed T the paper's 1-Margules closure is exactly the ABC equation.
        # Fig. 7a: the two infinite-dilution endpoints. Fig. 7b: the dashed
        # gE/RT curve at adsorbed (rather than gas) mole fraction x1=.5.
        abc = ABCRAST(pure, -1.138, .070)
        self.assertAlmostEqual(math.exp(abc.state([0, 1.378])["log_gamma"][0]), .50, delta=.006)
        self.assertAlmostEqual(math.exp(abc.state([1.378, 0])["log_gamma"][1]), .55, delta=.006)
        y_half = brentq(lambda y: abc.state([1.378*y, 1.378*(1-y)])["x"][0]-.5, 0, 1)
        equimolar = abc.state([1.378*y_half, 1.378*(1-y_half)])
        self.assertAlmostEqual(equimolar["x"] @ equimolar["log_gamma"], -.161, delta=.003)

    def test_published_water_ethanol_component_loadings(self):
        # Krishna and van Baten, 10.1016/j.memsci.2024.122635, SI Table S5, Fig. S55d.
        # Use the authors' dual-site Langmuir-Freundlich pure functions only for
        # this reproduction, since the catalogue workflow uses fitted DSL inputs.
        class DualSiteSips:
            def __init__(self, params):
                self.sites = [PureIsotherm("S", [q, 1e5*b**(1/nu), nu]) for q, b, nu in params]

            def evaluate_log(self, logf):
                return np.sum([site.evaluate_log(logf) for site in self.sites], axis=0)

        water = DualSiteSips([(6.45, 2.776e-17, 4.3), (2.4, 1.300e-5, 1.06)])
        ethanol = DualSiteSips([(1.6, 9.962e-3, .88), (1.2, 9.160e-5, .66)])
        model = Margules3RAST([water, ethanol], -7.066, -1.858, .293)
        predicted = model([.05, .05])  # DDR, 300 K, 10 kPa, equimolar gas
        np.testing.assert_allclose(predicted, [1.21, 1.53], rtol=0, atol=.015)
        reverse = Margules3RAST([ethanol, water], -1.858, -7.066, .293)
        np.testing.assert_allclose(reverse([.05, .05])[::-1], predicted)

    def test_published_mordenite_activities(self):
        # Vyawahare et al. Table 1, Table S1 and Fig. 2c at 303.15 K.
        # Red lines at y1=.5, digitized from the 2034 x 606-pixel Fig. 2.
        h2s = ThermodynamicLangmuir(2.78, 75.08, -3.09)
        co2 = ThermodynamicLangmuir(4.14, 1.632, -2.42)
        propane = ThermodynamicLangmuir(1.27, 41.04, -3.02)
        rows = [((h2s, co2), .156, -2.71, .877),
                ((propane, co2), .410, -4.66, .386),
                ((propane, h2s), .081, -5.25, .192)]
        for pure, pressure, tau, expected in rows:
            model = SPDaNRTLRAST(pure, tau, site_capacity=1/.240)
            self.assertAlmostEqual(model.state([pressure/2]*2)["x"][0], expected, delta=.005)

    def test_constant_margules_published_parameters_and_dilute_limit(self):
        from mixture_isotherms.adsorbed_solution.rast_reference import CompositionMargulesRAST
        pure = [PureIsotherm("L", [1., 1.]), PureIsotherm("L", [1., 1.])]
        # Kaur & Marshall Table 2, H2O/CO2 on CALF-20 at 295 K: A=4000 J/mol.
        # Jung et al. Table 2, CH4/C2H6. At equimolar adsorbed composition
        # their Eqs. 6–7 give ln(gamma_1)=A21/4, ln(gamma_2)=A12/4.
        a = 4000/(8.314462618*295)
        for a12, a21 in [(a, a), (.4659, 1.3587), (-7.717, -4.083)]:
            model = CompositionMargulesRAST(pure, a12, a21)
            gamma = np.exp([a21/4, a12/4])
            for p0 in (1., 1.e-7):
                state = model.state(0.5*p0*gamma)
                np.testing.assert_allclose(state["x"], [.5, .5], atol=1.e-10)
                np.testing.assert_allclose(np.exp(state["log_gamma"]), gamma, rtol=1.e-10)
                np.testing.assert_allclose(state["n"], [.5*p0/(1+p0)]*2, rtol=1.e-10)
                self.assertEqual(state["inverse_total_loading_excess_term"], 0.)
            np.testing.assert_allclose(model([0., .4]), [0., .4/1.4])
            f = np.array([.4, .72])
            steps = np.eye(2)*1.e-5
            j = np.column_stack([(model(f*np.exp(d))-model(f*np.exp(-d)))/2.e-5 for d in steps])
            np.testing.assert_allclose(model.jac(f), j, rtol=2.e-6)
            np.testing.assert_allclose(j, j.T, rtol=2.e-6)
            reverse = CompositionMargulesRAST(pure[::-1], a21, a12)
            np.testing.assert_allclose(model(f), reverse(f[::-1])[::-1], rtol=1.e-10)
        np.testing.assert_allclose(CompositionMargulesRAST(pure, 0., 0.)(f), IASTModel(pure)(f))

    def test_constant_margules_phase_selection(self):
        from mixture_isotherms.adsorbed_solution.rast_reference import CompositionMargulesRAST
        pure = [PureIsotherm("L", [1., 1.]), PureIsotherm("L", [1., 1.])]
        model = CompositionMargulesRAST(pure, 3., 3.)
        with self.assertRaisesRegex(ValueError, "Coexisting"):
            model([.6, .6])
        # Equal pure-component curves, positive repulsion. A slight fugacity bias picks the gas-rich phase.
        left = model.state([.601, .6])
        self.assertGreater(left["x"][0], .9)
        np.testing.assert_allclose(left["n"], model([.6, .601])[::-1], atol=1.e-10)
        self.assertGreater(left["composition_curvature_factor"], 0.)

    def test_capacity_damping_and_fitted_margules_workflows(self):
        from mixture_isotherms.adsorbed_solution.rast_reference import CompositionMargulesRAST, capacity_damping
        pure = [PureIsotherm("DSL", [1., 1.9, 1.26, .7]),
                PureIsotherm("DSL", [1., 3.8, 2.26, .2])]
        c = capacity_damping(pure)
        # Krishna & van Baten (2024) SI Table S13, toluene/1-propanol on DAY-13.
        self.assertAlmostEqual(c, .375, delta=.0005)
        f = np.array([[.05, .07], [.8, .12], [.4, .7], [1.2, 2.2], [2., .17]])
        for key, model in (
            ("RAST_DSL_Margules1_const", CompositionMargulesRAST(pure, .7, .7)),
            ("RAST_DSL_Margules3_const", CompositionMargulesRAST(pure, .4659, 1.3587)),
            ("RAST_DSL_Margules3_capacity", Margules3RAST(pure, -4.818, .232, c)),
        ):
            q_cal = np.array([model(fi) for fi in f])
            fitted = fit_model(key, pure, (f, q_cal))
            np.testing.assert_allclose(fitted([.6, .35]), model([.6, .35]), atol=1.e-6)
            if key.endswith("capacity"):
                np.testing.assert_allclose(fitted.parameters, [-4.818, .232, c], atol=1.e-5)
                state = fitted.state([.6, .35])
                self.assertGreater(abs(state["inverse_total_loading_excess_term"]), 1.e-5)
                np.testing.assert_allclose(fitted.state([1.e-9, 2.e-9])["log_gamma"], 0., atol=1.e-7)
        with self.assertRaisesRegex(ValueError, "saturation capacities"):
            capacity_damping([object(), pure[1]])
        with self.assertRaisesRegex(ValueError, "two pure-component isotherms"):
            capacity_damping([])
        # The API also accepts pure-component isotherm objects from external callers.
        from types import SimpleNamespace
        for capacity in (0., -1., np.nan, np.inf, 1.e-320):
            invalid = SimpleNamespace(family="L", parameters=[capacity, 1.])
            with self.subTest(capacity=capacity), self.assertRaises(ValueError):
                capacity_damping([invalid, pure[1]])

    def test_published_day13_reference(self):
        from mixture_isotherms.adsorbed_solution.rast_reference import capacity_damping
        # S13 gives LF parameters in Pa**(-nu); this API uses (b*f_bar)**nu.
        pure = [PureIsotherm("S", [q, 1.e5*b**(1/nu), nu])
                for q, b, nu in [(2.26, .2585, .74), (3.26, .09743, .56)]]
        model = Margules3RAST(pure, -4.818, .232, .375)  # printed C is rounded.
        self.assertAlmostEqual(capacity_damping(pure), .375, delta=.0005)
        # Independent scalar inversion of Eqs. S32–S39, at x_toluene=.25 and 1.06 kPa.
        state = model.state(np.array([88.2830053, 971.716995])/1.e5)
        np.testing.assert_allclose(state["n"], [.669815563, 2.009446688], rtol=1.e-7)
        np.testing.assert_allclose(np.exp(state["log_gamma"]), [.27919204, .63510094], rtol=1.e-7)

    def test_temperature_laws_and_calibration(self):
        temp = 300.
        abc = ABCRAST.from_temperature_law(self.pure, a_j_mol=-11500, b_j_mol_k=14.53,
                                            c_kg_mol=.096, temperature_k=temp)
        self.assertAlmostEqual(abc.strength, (-11500+temp*14.53)/(8.314462618*temp))
        anrtl = SPDaNRTLRAST.from_temperature_law(self.pure, b12_k=-600, site_capacity=2.,
                                                  temperature_k=temp)
        self.assertEqual(anrtl.tau_infinity, -2.)
        f = np.array([[.05, .07], [.8, .12], [.4, .7], [1.2, 2.2], [2., .17]])
        for key, model in zip(("RAST_DSL_ABC", "RAST_DSL_SPD_aNRTL", "RAST_DSL_vanLaar", "RAST_DSL_Margules3"),
                              self.models):
            calibration = np.array([model(v) for v in f])
            fitted = fit_model(key, self.pure, (f, calibration), site_capacity=2.)
            np.testing.assert_allclose(fitted([.6, .35]), model([.6, .35]), atol=1.e-6)
