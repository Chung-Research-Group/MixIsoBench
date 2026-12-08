"""Extended BET workflows with a known saturation fugacity (--saturation-fugacity)."""

import csv
import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

import numpy as np

from mixture_isotherms.cli import main
from mixture_isotherms.langmuir import cohort


def bet(f, q_m, b, f_sat):
    """BET isotherm in the form of the library: q_m u / ((1 - v)(1 + u - v)), u = b f, v = f / f_sat."""
    u, v = b * f, f / f_sat
    return q_m * u / ((1 - v) * (1 + u - v))


F = np.linspace(0.005, 0.6, 14)
F_SAT = (0.9, 1.4)
PURE = ((F, bet(F, 3.0, 40.0, F_SAT[0])), (F, bet(F, 2.0, 6.0, F_SAT[1])))


class SaturationFugacityTests(unittest.TestCase):
    def test_fixed_saturation_returns_the_generating_bet_parameters(self):
        model = cohort.train("BET_free", PURE, saturation_fugacity=F_SAT)
        np.testing.assert_allclose(model.parameters[0], [3.0, 40.0, 1 / F_SAT[0]], rtol=1e-6)
        np.testing.assert_allclose(model.parameters[1], [2.0, 6.0, 1 / F_SAT[1]], rtol=1e-6)

    def test_multilayer_constant_is_exactly_one_over_the_saturation_fugacity(self):
        for workflow in ("BET_free", "BET_common"):
            with self.subTest(workflow=workflow):
                p = cohort.train(workflow, PURE, saturation_fugacity=(1.2, None)).parameters
                self.assertEqual(p[0][2], 1 / 1.2)
        for workflow in ("DBET_free_aligned", "DBET_common_aligned", "DBET_common_crossed"):
            with self.subTest(workflow=workflow):
                p = cohort.train(workflow, PURE, saturation_fugacity=F_SAT).parameters
                self.assertEqual((p[0][2], p[0][5]), (1 / F_SAT[0], 1 / F_SAT[0]))
                self.assertEqual((p[1][2], p[1][5]), (1 / F_SAT[1], 1 / F_SAT[1]))

    def test_ees_holds_the_first_gas_only(self):
        # In DBET_common_EES the second gas has no multilayer term.
        p = cohort.train("DBET_common_EES", PURE, saturation_fugacity=F_SAT).parameters
        self.assertEqual((p[0][2], p[0][5]), (1 / F_SAT[0], 1 / F_SAT[0]))
        self.assertEqual((p[1][2], p[1][5]), (0.0, 0.0))

    def test_without_saturation_the_fit_is_unchanged(self):
        for workflow in ("BET_free", "BET_common", "DBET_free_aligned", "DBET_common_EES"):
            with self.subTest(workflow=workflow):
                default = cohort.train(workflow, PURE).parameters
                none = cohort.train(workflow, PURE, saturation_fugacity=(None, None)).parameters
                np.testing.assert_array_equal(default, none)

    def test_the_fixed_model_diverges_at_the_saturation_fugacity(self):
        model = cohort.train("BET_free", PURE, saturation_fugacity=F_SAT)
        q1, _, _ = model([0.999 * F_SAT[0], 0.0])
        q2, _, _ = model([0.99 * F_SAT[0], 0.0])
        self.assertGreater(q1, 5 * q2)
        with self.assertRaises(ValueError):
            model([F_SAT[0], 0.0])

    def test_rejected_inputs(self):
        cases = {"below the data": (0.5, None), "negative": (-1.0, None), "one value": (0.9,)}
        for name, value in cases.items():
            with self.subTest(case=name), self.assertRaises(ValueError):
                cohort.train("BET_free", PURE, saturation_fugacity=value)
        with self.assertRaisesRegex(ValueError, "no multilayer term"):
            cohort.train("EL_free", PURE, saturation_fugacity=F_SAT)


class SaturationFugacityCLITests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for name, (f, q) in zip(("A", "B"), PURE):
            with (self.root / f"pure_{name}.csv").open("w", newline="") as out:
                w = csv.writer(out)
                w.writerow(["T_K", "f_bar", "q_mol_kg", "component"])
                w.writerows([[300.0, fi, qi, name] for fi, qi in zip(f, q)])
        with (self.root / "states.csv").open("w", newline="") as out:
            w = csv.writer(out)
            w.writerow(["state_id", "T_K", "P_bar_abs", "y1"])
            w.writerows([["s1", 300.0, 0.5, 0.3], ["s2", 300.0, 0.5, 0.7]])

    def predict(self, *extra):
        out = self.root / "pred.csv"
        rc = main(["predict", "--pure-1", str(self.root / "pure_A.csv"), "--pure-2", str(self.root / "pure_B.csv"),
                   "--states", str(self.root / "states.csv"), "--output", str(out), *extra])
        self.assertEqual(rc, 0)
        with out.open(newline="") as f:
            return list(csv.DictReader(f))

    def saturation_file(self, rows):
        path = self.root / "f_sat.csv"
        with path.open("w", newline="") as out:
            w = csv.writer(out)
            w.writerow(["T_K", "component", "f_sat_bar"])
            w.writerows(rows)
        return path

    def test_cli_uses_the_saturation_fugacity_of_each_gas(self):
        path = self.saturation_file([[300.0, "A", F_SAT[0]], [300.0, "2", F_SAT[1]]])
        rows = self.predict("--workflow", "BET_free", "--saturation-fugacity", str(path))
        model = cohort.train("BET_free", PURE, saturation_fugacity=F_SAT)
        for row in rows:
            with self.subTest(state=row["state_id"]):
                self.assertEqual(row["status"], "ok")
                p = float(row["P_bar_abs"]) * np.array([float(row["y1"]), 1 - float(row["y1"])])
                q1, q2, _ = model(p)
                self.assertAlmostEqual(float(row["q1_pred_mol_kg"]), q1, places=10)
                self.assertAlmostEqual(float(row["q2_pred_mol_kg"]), q2, places=10)

    def test_cli_rejects_bad_saturation_inputs(self):
        cases = {
            "unknown component": ([[300.0, "C", 1.0]], ("--workflow", "BET_free")),
            "duplicate row": ([[300.0, "A", 1.0], [300.0, "1", 1.1]], ("--workflow", "BET_free")),
            "no BET workflow": ([[300.0, "A", 1.0]], ("--workflow", "EL_free")),
            "heat fit": ([[300.0, "A", 1.0]], ("--workflow", "BET_free", "--temperature-fit", "heat")),
        }
        for name, (rows, extra) in cases.items():
            with self.subTest(case=name), redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as stop:
                path = self.saturation_file(rows)
                main(["predict", "--pure-1", str(self.root / "pure_A.csv"),
                      "--pure-2", str(self.root / "pure_B.csv"), "--states", str(self.root / "states.csv"),
                      "--output", str(self.root / "pred.csv"), "--saturation-fugacity", str(path), *extra])
            self.assertEqual(stop.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
