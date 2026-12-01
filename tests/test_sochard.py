import unittest

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.sochard import OrdinaryNRTLRAST, OrdinaryUNIQUACRAST, fit_model


def mek_ipa_reference():
    """Sochard et al. Tables 2/4, methyl ethyl ketone and isopropanol on carbon at 303.15 K.

    Table 4 gives equilibrium partial pressures (Pa) and mmol/g (= mol/kg).
    Table 2 affinities are in 1/Pa. Convert both to the package's bar units.
    """
    raw = np.array([
        [3.98, 35.66, .489, 1.597], [8.83, 69.45, .664, 2.135],
        [14.12, 104.85, .709, 2.420], [18.66, 126.55, .712, 2.479],
        [4.81, 11.88, .818, .592], [11.23, 23.22, 1.118, .822],
        [20.65, 38.80, 1.453, 1.109], [30.83, 55.22, 1.421, 1.137],
        [38.76, 69.89, 1.651, 1.342], [11.43, 5.22, 1.313, .173],
        [31.80, 12.21, 1.915, .245], [54.88, 19.27, 2.249, .310],
        [84.72, 26.88, 2.297, .328], [105.92, 32.82, 2.278, .342],
        [7.75, 45.16, .447, 1.393], [15.05, 89.55, .581, 2.018],
        [22.41, 136.91, .751, 2.369], [31.49, 185.21, .772, 2.580],
        [8.57, 14.95, .810, .468], [20.57, 33.02, 1.242, .856],
        [41.63, 62.26, 1.448, 1.207], [60.48, 87.87, 1.487, 1.295],
        [32.13, 11.47, 1.516, .117], [57.74, 19.29, 2.115, .292],
        [104.57, 33.31, 2.113, .348]])
    pure = [PureIsotherm("T", [3.18, .0365e5, 1.71]), PureIsotherm("T", [3.77, .0270e5, 1.27])]
    return pure, raw[:, :2]/1.e5, raw[:, 2:]


class SochardTests(unittest.TestCase):
    def setUp(self):
        self.pure = [PureIsotherm("L", [3., 2.]), PureIsotherm("L", [2., .8])]
        self.nrtl = OrdinaryNRTLRAST(self.pure, -.178, 1.963, .2974)
        self.uniquac = OrdinaryUNIQUACRAST(self.pure, 1.0919744384510301, .37452902779205477,
                                           [2.1055, .92], [1.972, 1.4])

    def test_independent_activity_values(self):
        # DDBST ethanol–water exercise as documented in thermo.nrtl.NRTL_gammas
        # and thermo.uniquac.UNIQUAC_gammas. Tests directional interaction
        # parameters, combinatorial term, and group-size conventions.
        x = [.252, .748]
        np.testing.assert_allclose(np.exp(self.nrtl.log_activities(x)),
                                   [1.9363183763514304, 1.1537609663170014], rtol=1e-12)
        np.testing.assert_allclose(np.exp(self.uniquac.log_activities(x)),
                                   [2.35875137797083, 1.2442093415968987], rtol=1e-12)

    def test_rast_limits(self):
        for model in (self.nrtl, self.uniquac):
            f = np.array([.5, .7])
            s = model.state(f)
            np.testing.assert_allclose(model([.4, 0]), [self.pure[0].loading(.4), 0])
            self.assertEqual(s["inverse_total_loading_excess_term"], 0.)
            self.assertAlmostEqual(1./s["n"].sum(), sum(x/p.loading(p0) for x,p,p0
                                   in zip(s["x"], self.pure, s["P0"])))
            steps = np.eye(2)*1e-5
            numeric_j = np.column_stack([(model(f*np.exp(d))-model(f*np.exp(-d)))/2e-5
                                         for d in steps])
            np.testing.assert_allclose(s["J"], numeric_j, rtol=2e-6)
            # Non-unit gamma at low pressure makes the binary Henry limit differ
            # from the superposition of the two pure-gas Henry coefficients.
            self.assertGreater(np.max(np.abs(model.state(f*1.e-8)["log_gamma"])), .01)
        with self.assertRaisesRegex(ValueError, "structural"):
            OrdinaryUNIQUACRAST(self.pure, 1., 1., None, None)

    def test_forward_adsorption_at_known_composition_and_spreading_pressure(self):
        # Direct construction from the checked gamma values and analytical
        # Langmuir standard states. This does not call the RAST root solver.
        x = np.array([.252, .748])
        psi = 1.2
        capacity, affinity = np.array([[3., 2.], [2., .8]]).T
        p0 = np.expm1(psi/capacity)/affinity
        unary = capacity*(-np.expm1(-psi/capacity))
        expected = x/np.sum(x/unary)
        for model, gamma in ((self.nrtl, [1.9363183763514304, 1.1537609663170014]),
                             (self.uniquac, [2.35875137797083, 1.2442093415968987])):
            result = model.state(x*gamma*p0)
            np.testing.assert_allclose(result["n"], expected, rtol=1e-12)
            np.testing.assert_allclose(result["psi"], psi, rtol=1e-12)

    def test_published_adsorption_data_against_independent_iast(self):
        # Calculate Eq. 6 by quadrature and solve directly for adsorbed mole
        # fraction, independently of the package's hypergeometric equation.
        pure, f, q = mek_ipa_reference()
        def unary(p, parameters):
            capacity, b, t = parameters
            return capacity*b*p/(1 + (b*p)**t)**(1/t)
        def psi(p, parameters):
            _, b, _ = parameters
            return quad(lambda u: unary(np.expm1(u)/b, parameters)/(-np.expm1(-u)),
                        0., np.log1p(b*p), epsabs=1e-12)[0]
        reference = []
        for gas in f:
            def equal_spreading(x):
                return psi(gas[0]/x, pure[0].parameters) - psi(gas[1]/(1-x), pure[1].parameters)
            x1 = brentq(equal_spreading, 1e-8, 1-1e-8)
            x = np.array([x1, 1-x1])
            q0 = [unary(p, iso.parameters) for p, iso in zip(gas/x, pure)]
            reference.append(x/np.sum(x/q0))
        calculated = [IASTModel(pure)(gas) for gas in f]
        np.testing.assert_allclose(calculated, reference, rtol=1e-9)
        self.assertAlmostEqual(np.sqrt(np.mean(((reference-q)/q)**2)), .7719649278, places=8)

    def test_nrtl_recovery_at_withheld_compositions(self):
        # Explicit binary equations generate the calibration conditions without
        # calling the equilibrium solver or the activity-model implementation.
        tau12, tau21, alpha = -.178, 1.963, .2974
        g12, g21 = np.exp(-alpha*np.array([tau12, tau21]))
        def point(x1, psi):
            x2 = 1-x1
            d1, d2 = x1+x2*g21, x2+x1*g12
            log_gamma = np.array([x2*x2*(tau21*(g21/d1)**2 + tau12*g12/d2**2),
                                  x1*x1*(tau12*(g12/d2)**2 + tau21*g21/d1**2)])
            x = np.array([x1, x2])
            capacity, affinity = np.array([[3., 2.], [2., .8]]).T
            p0 = np.expm1(psi/capacity)/affinity
            unary = capacity*(-np.expm1(-psi/capacity))
            return x*np.exp(log_gamma)*p0, x/np.sum(x/unary)
        calibration = [point(x, potential) for x, potential in
                       ((.04,.2), (.15,.65), (.29,1.2), (.43,.4), (.62,2.), (.82,.35), (.94,1.4))]
        fitted = fit_model("RAST_T_Sochard_NRTL", self.pure, tuple(zip(*calibration)))
        for x, potential in ((.08,.4), (.37,2.), (.73,1.2)):
            fugacity, expected = point(x, potential)
            np.testing.assert_allclose(fitted(fugacity), expected, rtol=2e-6)
