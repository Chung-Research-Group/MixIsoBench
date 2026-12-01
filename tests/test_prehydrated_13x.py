import unittest

from mixture_isotherms.calculators.prehydrated_13x import co2_loading


class PrehydratedZeoliteTests(unittest.TestCase):
    def test_dry_reference_parameters(self):
        # At P=1/b0 and T=T0 the dry Sips isotherm has half its capacity.
        self.assertAlmostEqual(co2_loading(323.15, 1 / 9.561, 0), 4.279 / 2)
        self.assertEqual(co2_loading(363.15, 0, 0.415), 0)

    def test_measured_series(self):
        # Values of CO2 in mol/kg from the authors' AIF files, SI 001.
        # These are regression data rather than independent validation.
        measured = [
            (323.15, 0.1, 0.166, 1.4158),
            (323.15, 0.1, 0.332, 0.8207),
            (343.15, 0.1, 0.165, 0.97245),
            (343.15, 0.1, 0.391, 0.4243),
            (363.15, 0.105, 0.162, 0.5906),
            (363.15, 0.105, 0.415, 0.2763),
        ]
        for temperature, pressure, fraction, uptake in measured:
            with self.subTest(temperature=temperature, fraction=fraction):
                self.assertAlmostEqual(co2_loading(temperature, pressure, fraction), uptake, delta=0.15)
        self.assertAlmostEqual(co2_loading(343.15, 0.1, 0.165), 0.9711352829)

    def test_domain(self):
        for values in [(298.15, 0.1, 0.1), (323.15, 0.4, 0), (323.15, -0.1, 0.1),
                       (323.15, 0.1, 0.42), (323.15, 0.1, float("nan"))]:
            with self.subTest(values=values), self.assertRaises(ValueError):
                co2_loading(*values)
