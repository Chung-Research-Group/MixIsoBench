import csv
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from mixture_isotherms.core import temperature
from mixture_isotherms import web
from mixture_isotherms.cli import main, read_pure_pair
from mixture_isotherms.web import Session

R = 8.314462618
# Two Langmuir sites for each gas: capacity (mol/kg), affinity at 300 K (1/bar), -dU (J/mol).
SITES = {"CO2": ((1.0, 6.0, 30e3), (0.7, 0.14, 20e3)), "CH4": ((1.0, 1.15, 18e3), (0.7, 0.055, 12e3))}
FUGACITY = np.geomspace(1e-3, 10.0, 18)


def affinity(b, energy, t):
    return b * np.exp(energy / R * (1 / t - 1 / 300.0))


def pure_loading(gas, t, f):
    return sum(q * affinity(b, h, t) * f / (1 + affinity(b, h, t) * f) for q, b, h in SITES[gas])


def mixture_loading(t, f1, f2):
    """The generating model: each site takes the two gases in competition (aligned sites)."""
    out = []
    for gas in SITES:
        total = 0.0
        for site, (q, b, h) in enumerate(SITES[gas]):
            b1, b2 = (affinity(SITES[g][site][1], SITES[g][site][2], t) for g in SITES)
            total += q * affinity(b, h, t) * (f1 if gas == "CO2" else f2) / (1 + b1 * f1 + b2 * f2)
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


class TemperatureFit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temperatures = [280.0, 300.0, 320.0]
        cls.tables = [pure_text(gas, cls.temperatures) for gas in SITES]
        with tempfile.TemporaryDirectory() as folder:
            paths = []
            for n, text in enumerate(cls.tables, 1):
                paths.append(Path(folder) / f"pure_{n}.csv")
                paths[-1].write_text(text)
            cls.curves, _ = read_pure_pair(*paths)

    def test_fit_recovers_the_generating_parameters(self):
        model = temperature.train("DSL_free_aligned", self.curves)
        self.assertEqual(model.t_ref, 300.0)
        for g, gas in enumerate(SITES):
            (q1, b1, h1), (q2, b2, h2) = SITES[gas]
            np.testing.assert_allclose(model.reference[g], [q1, b1, q2, b2], rtol=2e-4)
            np.testing.assert_allclose(model.delta_u()[g], [-h1 / 1000, -h2 / 1000], rtol=2e-4)
        # The affinities at a temperature without data follow from the fit.
        np.testing.assert_allclose(model.parameters(310.0)[0][1], affinity(6.0, 30e3, 310.0), rtol=2e-4)
        self.assertEqual(model.measured(300.0), [True, True])
        self.assertEqual(model.measured(310.0), [False, False])
        single = temperature.train("EL_free", self.curves)
        self.assertEqual(single.reference.shape, (2, 2))
        self.assertTrue(np.all(single.delta_u() < 0))

    def test_prediction_at_a_temperature_without_pure_data(self):
        # The aligned dual-site model generated the data, so it must give the mixture loadings at 290 K and 310 K.
        model = temperature.train("DSL_free_aligned", self.curves)
        for t, p, y in ((290.0, 1.0, 0.3), (310.0, 3.0, 0.7), (300.0, 0.5, 0.5)):
            q1, q2, outside = model.at(t)(np.array([p * y, p * (1 - y)]))
            np.testing.assert_allclose([q1, q2], mixture_loading(t, p * y, p * (1 - y)), rtol=1e-3)
            self.assertFalse(outside)
        # Every workflow with a temperature term gives finite loadings there.
        for workflow in sorted(temperature.IDS):
            q1, q2, _ = temperature.train(workflow, self.curves).at(290.0)(np.array([0.3, 0.7]))
            self.assertTrue(np.isfinite([q1, q2]).all() and q1 > 0 and q2 > 0, workflow)

    def test_constrained_fits_keep_their_constraint(self):
        common = temperature.train("EL_common", self.curves)
        self.assertAlmostEqual(common.reference[0][0], common.reference[1][0])
        aligned = temperature.train("DSL_common_aligned", self.curves).reference
        np.testing.assert_allclose(aligned[0][[0, 2]], aligned[1][[0, 2]])
        crossed = temperature.train("DSL_common_crossed", self.curves).reference
        np.testing.assert_allclose(crossed[0][[0, 2]], crossed[1][[2, 0]])
        ees = temperature.train("DSL_common_EES", self.curves)
        self.assertAlmostEqual(ees.reference[1][1], ees.reference[1][3])
        self.assertAlmostEqual(ees.energy[1][0], ees.energy[1][1])
        sequential = temperature.train("DSL_sequential_EES", self.curves)
        # The other gas has one affinity and one energy on the two sites of the stronger gas.
        j = 0 if sequential.reference[0][1] == sequential.reference[0][3] else 1
        np.testing.assert_allclose(sequential.reference[j][[0, 2]], sequential.reference[1 - j][[0, 2]])
        self.assertEqual(sequential.energy[j][0], sequential.energy[j][1])

    def test_inputs(self):
        with self.assertRaisesRegex(ValueError, "no pure-component isotherm with a temperature term"):
            temperature.train("Toth_consistent", self.curves)
        one = [{300.0: curve[300.0]} for curve in self.curves]
        with self.assertRaisesRegex(ValueError, "two temperatures or more"):
            temperature.train("EL_free", one)
        self.assertEqual(len(temperature.IDS), 21)

    def test_driver_and_command_line(self):
        rows = [(290.0, 1.0, 0.3), (300.0, 2.0, 0.5), (310.0, 3.0, 0.7)]
        states = states_text(rows)
        plain = Session(*self.tables, states=states)
        fitted = Session(*self.tables, states=states, temperature_fit=True)
        workflows = ["DSL_free_aligned", "IAST_DSL", "Toth_consistent"]
        one = {(r["state_id"], r["workflow"]): r for r in plain.benchmark(workflows)["rows"]}
        two = {(r["state_id"], r["workflow"]): r for r in fitted.benchmark(workflows)["rows"]}
        # Without the temperature fit, only the state at a measured temperature has predictions.
        self.assertEqual(one["s1", "DSL_free_aligned"]["status"], "missing_pure_temperature")
        self.assertEqual(one["s2", "DSL_free_aligned"]["status"], "ok")
        # With it, the workflows with a temperature term predict all three states. The others do not change.
        for state in ("s1", "s2", "s3"):
            self.assertEqual(two[state, "DSL_free_aligned"]["status"], "ok")
            self.assertLess(two[state, "DSL_free_aligned"]["q1_abs_pct_error"], 0.1)
            self.assertEqual(two[state, "IAST_DSL"]["status"], "ok")
        self.assertEqual(two["s1", "DSL_free_aligned"]["detail"], "temperature fit; no pure-component data at this temperature")
        self.assertEqual(two["s2", "DSL_free_aligned"]["detail"], "temperature fit")
        self.assertEqual(two["s1", "Toth_consistent"]["status"], "missing_pure_temperature")
        self.assertEqual(two["s2", "Toth_consistent"]["q1_pred_mol_kg"], one["s2", "Toth_consistent"]["q1_pred_mol_kg"])
        self.assertEqual(fitted.info()["temperature_fit"], "sites")           # True is the site-energy fit
        self.assertFalse(plain.info()["temperature_fit"])
        self.assertEqual(sum(row["temperature"] for row in fitted.catalog()), 21)

        # Analysis at 290 K, where the pure-component tables have no data.
        pressures, y1 = np.geomspace(0.05, 5.0, 5), np.linspace(0.1, 0.9, 5)
        fitted.analyze(workflows, [300.0, 290.0], pressures, y1)
        out = fitted.reports(floor=1.0)
        self.assertEqual(out["temperatures"], [290.0, 300.0])
        cold, warm = out["reports"]
        self.assertFalse(cold["measured"])
        self.assertTrue(warm["measured"] and cold["temperature_fit"])
        self.assertEqual(cold["pure"][0]["f"], [])
        w = workflows.index("DSL_free_aligned")
        np.testing.assert_allclose([cold["q1"][w][2][2], cold["q2"][w][2][2]],
                                   mixture_loading(290.0, pressures[2] * y1[2], pressures[2] * (1 - y1[2])), rtol=1e-3)
        table = {row["workflow"]: row for row in cold["table"]}
        self.assertTrue(table["DSL_free_aligned"]["retained"])
        self.assertLess(table["DSL_free_aligned"]["nrmse_mean"], 0.05)
        np.testing.assert_allclose(table["DSL_free_aligned"]["energy"][0], [-30.0, -20.0], rtol=1e-3)
        self.assertIsNone(table["Toth_consistent"]["energy"])
        self.assertFalse(table["Toth_consistent"]["retained"])           # no pure-component data at 290 K and no temperature term
        self.assertIsNone(table["Toth_consistent"]["nrmse_mean"])        # its fits at other temperatures do not count here
        self.assertAlmostEqual(cold["best_nrmse"], min(table[w]["nrmse_mean"] for w in ("DSL_free_aligned", "IAST_DSL")))
        with self.assertRaisesRegex(ValueError, "290"):
            plain.analyze(workflows, [290.0], pressures, y1)

        opened = json.loads(web.call("open", json.dumps({"pure_1": self.tables[0], "pure_2": self.tables[1],
                                                         "temperature_fit": True})))
        self.assertTrue(opened["info"]["temperature_fit"])
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            for n, text in enumerate(self.tables, 1):
                (folder / f"pure_{n}.csv").write_text(text)
            (folder / "states.csv").write_text(states)
            base = ["predict", "--pure-1", str(folder / "pure_1.csv"), "--pure-2", str(folder / "pure_2.csv"),
                    "--states", str(folder / "states.csv"), "--workflow", "DSL_free_aligned", "--workflow", "Toth_consistent"]
            self.assertEqual(main(base + ["--temperature-fit", "--output", str(folder / "fit.csv")]), 0)
            rows = list(csv.DictReader(io.StringIO((folder / "fit.csv").read_text())))
            self.assertEqual([r["status"] for r in rows if r["workflow"] == "DSL_free_aligned"], ["ok"] * 3)
            self.assertEqual([r["status"] for r in rows if r["workflow"] == "Toth_consistent"],
                             ["missing_pure_temperature", "ok", "missing_pure_temperature"])


if __name__ == "__main__":
    unittest.main()
