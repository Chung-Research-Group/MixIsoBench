import csv
import tempfile
import unittest
from pathlib import Path

from mixture_isotherms.cli import main


class SochardCLITests(unittest.TestCase):
    def run_models(self, *options):
        data = Path(__file__).resolve().parents[1] / "examples" / "synthetic"
        with tempfile.TemporaryDirectory() as temporary:
            result = Path(temporary) / "predictions.csv"
            rc = main(["predict", "--pure-1", str(data/"pure_1.csv"), "--pure-2", str(data/"pure_2.csv"),
                       "--calibration", str(data/"calibration.csv"), "--states", str(data/"validation.csv"),
                       "--output", str(result), "--summary", str(Path(temporary)/"scores.csv"), *options])
            self.assertEqual(rc, 0)
            with result.open(encoding="utf8", newline="") as stream:
                return list(csv.DictReader(stream))

    def test_uniquac_withholds_predictions_without_structure(self):
        rows = self.run_models("--workflow", "RAST_T_Sochard_UNIQUAC")
        self.assertTrue(rows)
        for row in rows:
            self.assertEqual(row["status"], "requires_uniquac_parameters")
            self.assertEqual(row["q1_pred_mol_kg"], "")

    def test_prediction_through_cli(self):
        rows = self.run_models("--workflow", "RAST_T_Sochard_NRTL", "--workflow", "RAST_T_Sochard_UNIQUAC",
                               "--uniquac-volume", "1.2", "1.8", "--uniquac-surface", "1.2", "1.6")
        self.assertEqual({r["workflow"] for r in rows}, {"RAST_T_Sochard_NRTL", "RAST_T_Sochard_UNIQUAC"})
        for row in rows:
            self.assertIn(row["status"], {"ok", "extrapolated"})
            self.assertGreater(float(row["q1_pred_mol_kg"]), 0)
            self.assertGreater(float(row["q2_pred_mol_kg"]), 0)
