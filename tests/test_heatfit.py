import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from mixture_isotherms.core import heatfit
from mixture_isotherms import web
from mixture_isotherms.cli import main, read_pure_pair
from mixture_isotherms.web import Session

R = heatfit.R
# Two Langmuir sites for each gas: capacity (mol/kg) and affinity at 300 K (1/bar). One heat for each gas
# (kJ/mol), so that the isotherm at T is the isotherm at 300 K with a scaled fugacity.
SITES = {"CO2": ((1.0, 6.0), (0.7, 0.14)), "CH4": ((1.0, 1.15), (0.7, 0.055))}
HEAT = {"CO2": -30.0, "CH4": -18.0}
FUGACITY = np.geomspace(1e-3, 10.0, 18)
TEMPERATURES = [280.0, 300.0, 320.0]


def factor(gas, t):
    return np.exp(-HEAT[gas] * 1000.0 / R * (1 / t - 1 / 300.0))


def pure_loading(gas, t, f):
    return sum(q * b * factor(gas, t) * f / (1 + b * factor(gas, t) * f) for q, b in SITES[gas])


def mixture_loading(t, f1, f2):
    """The generating model: each site takes the two gases in competition (aligned sites)."""
    scaled = {"CO2": f1 * factor("CO2", t), "CH4": f2 * factor("CH4", t)}
    out = []
    for gas in SITES:
        total = 0.0
        for site, (q, b) in enumerate(SITES[gas]):
            total += q * b * scaled[gas] / (1 + sum(SITES[g][site][1] * scaled[g] for g in SITES))
        out.append(total)
    return out


def pure_text(gas, temperatures):
    lines = ["material,component,T_K,f_bar,q_mol_kg"]
    for t in temperatures:
        lines += [f"test,{gas},{t},{f:.10g},{q:.10g}" for f, q in zip(FUGACITY, pure_loading(gas, t, FUGACITY))]
    return "\n".join(lines) + "\n"


def states_text(rows):
    lines = ["state_id,T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg"]
    for n, (t, p, y) in enumerate(rows, 1):
        q1, q2 = mixture_loading(t, p * y, p * (1 - y))
        lines.append(f"s{n},{t},{p},{y},{q1:.10g},{q2:.10g}")
    return "\n".join(lines) + "\n"


def sips(parameters, f):
    capacity, b, n = parameters
    x = (b * f) ** (1.0 / n)
    return capacity * x / (1.0 + x)


def sips_pair(pure, binary=None):
    """A stand-in for a workflow: a Sips isotherm for each gas, without competition."""
    fitted = []
    for f, q in pure:
        start = [np.log(1.5 * q.max()), -np.log(np.median(f)), 0.0]
        fitted.append(np.exp(least_squares(lambda z: sips(np.exp(z), f) - q, start, xtol=1e-14, ftol=1e-14, gtol=1e-14).x))
    sips_pair.last = fitted
    return lambda f: (float(sips(fitted[0], f[0])), float(sips(fitted[1], f[1])), False)


class Steps(unittest.TestCase):
    def test_published_aim_parameters(self):
        # The Sips parameters and heats that AIM reports for CO2 and N2 on its example adsorbent (CO2.bliso and
        # N2.bliso of the AIM manuscript data: pressure in Pa, T_ref = 318 K for CO2). Exact isotherms from these
        # parameters must give the parameters back. On the measured data of AIM, this module gives dH = -24.852
        # (AIM: -24.858) and -16.361 (AIM: -16.362) kJ/mol.
        published = [((12.449814, 4.394091e-07, 1.364101), -24.85772), ((5.650217, 2.765329e-07, 1.182749), -16.36205)]
        pressure = np.geomspace(2e3, 7e6, 30)
        curves = [{t: (pressure, sips(parameters, pressure * heatfit.theta(dh, 318.0, t))) for t in (298.0, 318.0, 338.0)}
                  for parameters, dh in published]
        for log in (False, True):
            model = heatfit.train("sips", curves, sips_pair, t_ref=318.0, log=log)
            np.testing.assert_allclose(model.delta_h, [dh for _, dh in published], rtol=2e-4)
            self.assertTrue(model.refitted)
            self.assertLess(max(model.rmse), 1e-4)
            for fitted, (parameters, _) in zip(sips_pair.last, published):
                np.testing.assert_allclose(fitted, parameters, rtol=2e-3)
            for c, (_, dh) in enumerate(published):
                for t, value in model.factors[c]:
                    self.assertAlmostEqual(value, float(heatfit.theta(dh, 318.0, t)), delta=2e-4 * value)
            # The model at a temperature without data: the reference model at the scaled fugacities.
            f = np.array([4e4, 9e5])
            expected = [sips(parameters, f[c] * heatfit.theta(dh, 318.0, 308.0)) for c, (parameters, dh) in enumerate(published)]
            np.testing.assert_allclose(model.at(308.0)(f)[:2], expected, rtol=1e-3)
        self.assertEqual(heatfit.train("sips", curves, sips_pair).t_ref, 298.0)          # the default of AIM: the lowest

        # A fit that is not possible on the data of all temperatures (for example a table with one loading at each
        # fugacity): the model is then the fit at T_ref with the scaled fugacity.
        def one_isotherm_only(pure, binary=None):
            if len(pure[0][0]) > len(pressure):
                raise ValueError("one isotherm only")
            return sips_pair(pure, binary)
        model = heatfit.train("sips", curves, one_isotherm_only, t_ref=318.0)
        self.assertFalse(model.refitted)
        np.testing.assert_allclose(model.delta_h, [dh for _, dh in published], rtol=2e-4)
        np.testing.assert_allclose(model.at(318.0)(f)[:2], [sips(parameters, f[c]) for c, (parameters, _) in enumerate(published)], rtol=1e-6)
        with self.assertRaisesRegex(ValueError, "two temperatures or more"):
            heatfit.train("sips", [{318.0: curve[318.0]} for curve in curves], sips_pair)
        with self.assertRaisesRegex(ValueError, "reference temperature 300"):
            heatfit.train("sips", curves, sips_pair, t_ref=300.0)

    def test_heat_weights(self):
        # theta of -30 kJ/mol at 310 K and of -20 kJ/mol at 400 K, with T_ref = 300 K.
        temperatures = [300.0, 310.0, 400.0]
        factors = [1.0, float(heatfit.theta(-30.0, 300.0, 310.0)), float(heatfit.theta(-20.0, 300.0, 400.0))]
        aim, error = heatfit.heat(temperatures, factors, 300.0)
        equal, _ = heatfit.heat(temperatures, factors, 300.0, log=True)
        x = 1 / np.array(temperatures[1:]) - 1 / 300.0
        self.assertAlmostEqual(equal, -R / 1000.0 * float(np.sum(x * np.log(factors[1:])) / np.sum(x ** 2)), places=9)
        self.assertTrue(-30.0 < aim < equal < -20.0)        # the small theta at 400 K has little weight in the AIM form
        self.assertAlmostEqual(error, float(np.sqrt(np.mean((np.array(factors) - heatfit.theta(aim, 300.0, np.array(temperatures))) ** 2))))
        one, _ = heatfit.heat([300.0, 320.0], [1.0, float(heatfit.theta(-25.0, 300.0, 320.0))], 300.0)
        self.assertAlmostEqual(one, -25.0, places=6)
        with self.assertRaisesRegex(ValueError, "two temperatures or more"):
            heatfit.heat([300.0], [1.0], 300.0)

    def test_virial(self):
        a, b = np.array([-4000.0, 300.0, -40.0]), np.array([20.0, 1.0])
        loading = np.linspace(0.05, 3.0, 25)
        curve = {t: (np.exp(np.log(loading) + np.polyval(a[::-1], loading) / t + np.polyval(b[::-1], loading)), loading)
                 for t in (280.0, 300.0, 320.0)}
        found = heatfit.virial(curve, 3, 2)
        np.testing.assert_allclose(found["a"], a, rtol=1e-6)
        np.testing.assert_allclose(found["b"], b, rtol=1e-6)
        self.assertLess(found["rmse"], 1e-8)
        self.assertAlmostEqual(found["heat_zero"], R * a[0] / 1000.0, places=6)
        np.testing.assert_allclose(heatfit.virial_heat(found["a"], [0.0, 2.0]), [R * a[0] / 1000.0, R * (a[0] + 2 * a[1] + 4 * a[2]) / 1000.0], rtol=1e-6)
        with self.assertRaisesRegex(ValueError, "two temperatures or more"):
            heatfit.virial({300.0: curve[300.0]}, 2, 1)
        with self.assertRaisesRegex(ValueError, "more coefficients than points"):
            heatfit.virial({t: (f[:2], q[:2]) for t, (f, q) in curve.items()}, 5, 2)


class Workflows(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = [pure_text(gas, TEMPERATURES) for gas in SITES]
        with tempfile.TemporaryDirectory() as folder:
            paths = []
            for n, text in enumerate(cls.tables, 1):
                paths.append(Path(folder) / f"pure_{n}.csv")
                paths[-1].write_text(text)
            cls.curves, _ = read_pure_pair(*paths)

    def test_session(self):
        rows = [(290.0, 1.0, 0.3), (300.0, 2.0, 0.5), (310.0, 3.0, 0.7)]
        states = states_text(rows)
        session = Session(*self.tables, states=states, temperature_fit="heat")
        self.assertEqual(session.info()["temperature_fit"], "heat")
        self.assertEqual(session.info()["reference_temperature"], 280.0)
        workflows = ["DSL_free_aligned", "IAST_DSL", "Toth_consistent"]
        found = {(r["state_id"], r["workflow"]): r for r in session.benchmark(workflows)["rows"]}
        for state in ("s1", "s2", "s3"):
            for workflow in workflows:                      # each workflow predicts each state, also at 290 and 310 K
                self.assertEqual(found[state, workflow]["status"], "ok")
            self.assertLess(found[state, "DSL_free_aligned"]["q1_abs_pct_error"], 0.2)
            self.assertLess(found[state, "DSL_free_aligned"]["q2_abs_pct_error"], 0.2)
        self.assertEqual(found["s1", "DSL_free_aligned"]["detail"],
                         "heat fit: T_ref 280 K, dH -30.00 and -18.00 kJ/mol; no pure-component data at this temperature")
        self.assertEqual(found["s2", "DSL_free_aligned"]["detail"], "heat fit: T_ref 280 K, dH -30.00 and -18.00 kJ/mol")

        pressures, y1 = np.geomspace(0.05, 5.0, 5), np.linspace(0.1, 0.9, 5)
        session.analyze(workflows, [300.0, 290.0], pressures, y1)
        cold, warm = session.reports(floor=1.0)["reports"]
        self.assertFalse(cold["measured"])
        self.assertEqual((cold["temperature_fit"], cold["reference_temperature"]), ("heat", 280.0))
        w = workflows.index("DSL_free_aligned")
        np.testing.assert_allclose([cold["q1"][w][2][2], cold["q2"][w][2][2]],
                                   mixture_loading(290.0, pressures[2] * y1[2], pressures[2] * (1 - y1[2])), rtol=2e-3)
        table = {row["workflow"]: row for row in cold["table"]}
        np.testing.assert_allclose(table["DSL_free_aligned"]["heat"]["delta_h"], [-30.0, -18.0], rtol=1e-3)
        self.assertEqual(table["DSL_free_aligned"]["heat"]["t_ref"], 280.0)
        self.assertEqual([entry["T"] for entry in table["DSL_free_aligned"]["heat"]["theta"][0]], TEMPERATURES)
        self.assertIsNone(table["DSL_free_aligned"]["energy"])
        self.assertTrue(table["DSL_free_aligned"]["retained"])
        # A workflow without a Langmuir isotherm also has a heat and a pure-component fit error at 290 K.
        np.testing.assert_allclose(table["Toth_consistent"]["heat"]["delta_h"], [-30.0, -18.0], rtol=0.05)
        self.assertIsNotNone(table["Toth_consistent"]["nrmse_mean"])
        warm_table = {row["workflow"]: row for row in warm["table"]}
        self.assertLess(warm_table["DSL_free_aligned"]["nrmse_mean"], 0.05)

        other = Session(*self.tables, temperature_fit="heat", reference_temperature=300.0, equal_weights=True)
        self.assertEqual(other.info()["reference_temperature"], 300.0)
        row = next(r for r in other.evaluate(["DSL_free_aligned"], [other._grid_state(290.0, "a", 1.0, 0.3)])[1])
        self.assertTrue(row["detail"].startswith("heat fit: T_ref 300 K, dH -30.00 and -18.00 kJ/mol"))
        with self.assertRaisesRegex(ValueError, "reference temperature 290"):
            Session(*self.tables, temperature_fit="heat", reference_temperature=290.0)
        with self.assertRaisesRegex(ValueError, "Unknown temperature fit"):
            Session(*self.tables, temperature_fit="other")
        opened = json.loads(web.call("open", json.dumps({"pure_1": self.tables[0], "pure_2": self.tables[1],
                                                         "temperature_fit": "heat", "reference_temperature": 320})))
        self.assertEqual((opened["info"]["temperature_fit"], opened["info"]["reference_temperature"]), ("heat", 320.0))

    def test_tabulated_and_calibration(self):
        # The tabulated control: the table at T_ref (or of all temperatures, if these give one curve) with the scaled fugacity.
        session = Session(*self.tables, temperature_fit="heat")
        _, rows = session.evaluate(["IAST_tabulated", "IAST_DSL"], [session._grid_state(300.0, "a", 1.0, 0.3)])
        self.assertEqual([row["status"] for row in rows], ["ok", "ok"])
        # Straight lines between 18 points are below the isotherm, so the heat of the table has a small bias.
        np.testing.assert_allclose(session._cache["trained"]["IAST_tabulated", "heat"].delta_h, [-30.0, -18.0], rtol=0.05)
        np.testing.assert_allclose(rows[0]["q1_pred_mol_kg"], rows[1]["q1_pred_mol_kg"], rtol=0.02)

        # Binary calibration states at 300 K, with T_ref = 280 K: the fit uses them at the scaled fugacities.
        calibration = states_text([(300.0, p, y) for p in (0.5, 2.0, 6.0) for y in (0.2, 0.5, 0.8)])
        states = states_text([(290.0, 1.0, 0.3), (310.0, 3.0, 0.7)])
        fitted = Session(*self.tables, states=states, calibration=calibration, temperature_fit="heat")
        scored = {(r["state_id"], r["workflow"]): r for r in fitted.benchmark(["RAST_DSL"])["rows"]}
        for state in ("s1", "s2"):
            self.assertEqual(scored[state, "RAST_DSL"]["status"], "ok")
            self.assertLess(scored[state, "RAST_DSL"]["q1_abs_pct_error"], 5.0)
            self.assertIn("heat fit: T_ref 280 K", scored[state, "RAST_DSL"]["detail"])
        _, rows = fitted.evaluate(["RAST_DSL"], [fitted._grid_state(290.0, "a", 1.0, 0.3)])
        self.assertEqual(rows[0]["n_binary_states_supplied"], 9)
        missing = Session(*self.tables, states=states, temperature_fit="heat")
        self.assertEqual(missing.benchmark(["RAST_DSL"])["rows"][0]["status"], "missing_binary_calibration")

    def test_command_line(self):
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            for n, text in enumerate(self.tables, 1):
                (folder / f"pure_{n}.csv").write_text(text)
            (folder / "states.csv").write_text(states_text([(290.0, 1.0, 0.3), (300.0, 2.0, 0.5)]))
            pure = ["--pure-1", str(folder / "pure_1.csv"), "--pure-2", str(folder / "pure_2.csv")]
            self.assertEqual(main(["predict", *pure, "--states", str(folder / "states.csv"), "--workflow", "Toth_consistent",
                                   "--temperature-fit", "heat", "--reference-temperature", "300",
                                   "--output", str(folder / "fit.csv")]), 0)
            rows = list(csv.DictReader(io.StringIO((folder / "fit.csv").read_text())))
            self.assertEqual([r["status"] for r in rows], ["ok", "ok"])
            self.assertTrue(rows[0]["detail"].startswith("heat fit: T_ref 300 K"))

            self.assertEqual(main(["heat", *pure, "--workflow", "DSL_free_aligned", "--workflow", "Chen_gL_predictive",
                                   "--virial", "2", "1", "--equal-temperature-weights", "--output", str(folder / "heat.csv")]), 0)
            rows = list(csv.DictReader(io.StringIO((folder / "heat.csv").read_text())))
            heats = {r["component"]: float(r["dH_kJ_mol"]) for r in rows
                     if r["workflow"] == "DSL_free_aligned" and r["dH_kJ_mol"]}
            self.assertAlmostEqual(heats["CO2"], -30.0, delta=0.03)
            self.assertAlmostEqual(heats["CH4"], -18.0, delta=0.02)
            thetas = [r for r in rows if r["workflow"] == "DSL_free_aligned" and r["component"] == "CO2" and r["theta"]]
            self.assertEqual([float(r["T_K"]) for r in thetas], TEMPERATURES)
            self.assertAlmostEqual(float(thetas[1]["theta"]), float(heatfit.theta(-30.0, 280.0, 300.0)), delta=2e-4)
            self.assertIn("requires_area_ratios", next(r["detail"] for r in rows if r["workflow"] == "Chen_gL_predictive"))
            virial = [r for r in rows if r["method"] == "virial" and r["component"] == "CO2"]
            self.assertEqual(len(virial), 9)
            self.assertEqual(float(virial[0]["q_mol_kg"]), 0.0)


if __name__ == "__main__":
    unittest.main()
