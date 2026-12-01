import csv
import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from mixture_isotherms.cli import main


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"


def records(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class CLIValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def run_predict(self, states, *extra):
        pred = self.root / "result.csv"
        scores = self.root / "scores.csv"
        rc = main(["predict", "--pure-1", str(EXAMPLE/"pure_1.csv"),
                   "--pure-2", str(EXAMPLE/"pure_2.csv"), "--states", str(states),
                   "--output", str(pred), "--summary", str(scores), *extra])
        self.assertEqual(rc, 0)
        return records(pred), records(scores)

    def test_catalog_separates_numbered_workflows_and_control(self):
        buffer = io.StringIO()
        with redirect_stdout(buffer):
            main(["workflows"])
        rows = list(csv.DictReader(io.StringIO(buffer.getvalue())))
        self.assertEqual(len(rows), 112)
        self.assertEqual([int(r["row"]) for r in rows if r["row"]], list(range(1, 112)))
        self.assertEqual(sum(r["binary_calibration"].lower() == "true" for r in rows), 24)
        self.assertEqual(sum(r["user_data_status"] == "additional_control" for r in rows), 1)
        for row in rows:
            with self.subTest(workflow=row["workflow"]):
                self.assertRegex(row["origin_year"], r"^\d{4}$")
                self.assertRegex(row["origin_url"], r"^https?://[^/]+/")
                self.assertIn(row["origin_url"], row["source_urls"].split(";"))
                for field in ("origin_authors", "origin_role", "provenance"):
                    self.assertTrue(row[field].strip(), field)

    def test_grouped_catalog_matches_csv_and_labels_required_inputs(self):
        def display(*options):
            out = io.StringIO()
            with redirect_stdout(out):
                self.assertEqual(main(["workflows", *options]), 0)
            return out.getvalue()

        csv_output = display()
        self.assertEqual(csv_output, display("--format", "csv"))
        rows = list(csv.DictReader(io.StringIO(csv_output)))
        self.assertTrue({"workflow", "row", "model_family", "model_form", "fit", "binary_calibration",
                         "area_ratios_required", "user_data_status", "observable", "site_capacity_required",
                         "origin_year", "origin_url", "provenance", "source_urls"} <= set(rows[0]))
        grouped = display("--format", "grouped").splitlines()
        self.assertEqual(grouped[0], "111 numbered workflows in 8 model families")
        control_start = grouped.index("Additional control (outside the numbered catalogue)")
        numbered = grouped[:control_start]
        forms = [line.strip() for line in numbered if line.startswith("  ") and not line.startswith("    ")]
        self.assertCountEqual(forms, {r["model_form"] for r in rows if r["row"]})
        displayed = [line.strip().split("  |  ") for line in numbered if line.startswith("    ")]
        labels = dict(displayed)
        self.assertEqual(len(labels), 111)
        for row in rows:
            key = row["workflow"]
            if not row["row"]:
                self.assertTrue(any(line.strip().startswith(key + "  |  ") for line in grouped[control_start+1:]))
                continue
            legend = f"{row['row']}. {key}"
            index = numbered.index(f"    {legend}  |  {labels[legend]}")
            self.assertLess(numbered.index(row["model_family"]), index)
            self.assertLess(numbered.index("  " + row["model_form"]), index)
            self.assertTrue(labels[legend].startswith(row["fit"]))
            for field, tag in (("binary_calibration","[binary]"), ("area_ratios_required","[areas]"),
                               ("site_capacity_required","[capacity]")):
                self.assertEqual(tag in labels[legend], row[field] == "true")
            self.assertEqual("[composition only]" in labels[legend], row["observable"] == "adsorbed_composition")

        family = "Lattice and exchange models"
        subset = list(csv.DictReader(io.StringIO(display("--family", family))))
        self.assertEqual(subset, [row for row in rows if row["model_family"] == family])
        grouped_family = display("--family", family, "--format", "grouped")
        self.assertIn("CAMT_GM", grouped_family)
        self.assertNotIn("HIAS_binomial", grouped_family)

    def test_literature_selection_and_observables(self):
        from mixture_isotherms.cli import catalog, select_workflows
        registry = catalog()
        all_ids = select_workflows(["all"], registry)
        self.assertEqual(len(all_ids), 111)
        self.assertEqual(all_ids, select_workflows(["extended"], registry))
        self.assertEqual(all_ids[:44], select_workflows(["legacy44"], registry))
        self.assertNotIn("IAST_tabulated", select_workflows(None, registry))
        self.assertNotIn("IAST_tabulated", select_workflows(None, registry, True))
        self.assertEqual(select_workflows(["45", "IAST_JS", "IAST_tabulated"], registry),
                         ["IAST_JS", "IAST_tabulated"])
        with self.assertRaisesRegex(ValueError, "by itself"):
            select_workflows(["all", "IAST_tabulated"], registry)
        with self.assertRaisesRegex(ValueError, "Unknown workflow"):
            select_workflows(["9999"], registry)
        self.assertEqual(set(select_workflows(["extended"], registry)), set(registry) - {"IAST_tabulated"})
        rows, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "IAST_JS",
                                   "--workflow", "RAST_DSL_mNRTL", "--workflow", "RAST_DSL_SPD")
        for row in rows:
            if row["workflow"] == "IAST_JS":
                self.assertIn(row["status"], {"ok", "extrapolated"})
                self.assertAlmostEqual(float(row["x1_pred"])+float(row["x2_pred"]), 1.)
            else:
                self.assertEqual(row["status"], "missing_binary_calibration")
                self.assertEqual(row["q1_pred_mol_kg"], "")

    def test_camt_requires_a_physical_capacity(self):
        result, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "CAMT_GM")
        for row in result:
            self.assertEqual(row["status"], "requires_site_capacity")
            self.assertEqual(row["q1_pred_mol_kg"], "")
            self.assertEqual(row["site_capacity_mol_kg"], "")

    def test_component_and_total_validation(self):
        rows, scores = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "DSL_free_aligned")
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(r["status"] == "ok" for r in rows))
        self.assertLess(float(rows[0]["q1_abs_error_mol_kg"]), 1e-7)
        self.assertEqual(rows[0]["total_reference_source"], "sum_of_components")
        self.assertEqual(rows[2]["q2_abs_error_mol_kg"], "")
        self.assertEqual(rows[2]["q_total_abs_error_mol_kg"], "")
        self.assertEqual(rows[3]["q1_abs_error_mol_kg"], "")
        self.assertEqual(rows[3]["total_reference_source"], "provided")
        self.assertLess(float(rows[3]["q_total_abs_error_mol_kg"]), 1e-7)
        self.assertEqual([r["n_mae"] for r in scores], ["3", "2", "3"])

    def test_process_metadata_and_unmeasured_temperature(self):
        rows, scores = self.run_predict(EXAMPLE/"states.csv", "--workflow", "IAST_L")
        self.assertEqual(rows[1]["step"], "adsorption")
        self.assertEqual(rows[1]["cell"], "2")
        self.assertEqual(rows[3]["status"], "missing_pure_temperature")
        self.assertEqual(rows[3]["q1_pred_mol_kg"], "")
        self.assertTrue(all(row["n_reference"] == "0" and not row["mae_mol_kg"] for row in scores))

    def test_zero_reference_and_unsupported_binary_calibration(self):
        states = self.root/"states.csv"
        states.write_text("T_K,P_bar_abs,y1,q1_ref_mol_kg\n300,1,.12,0\n", encoding="utf-8")
        rows, scores = self.run_predict(states, "--workflow", "IAST_L", "--workflow", "RAST_T")
        self.assertGreater(float(rows[0]["q1_abs_error_mol_kg"]), 0)
        self.assertEqual(rows[0]["q1_abs_pct_error"], "")
        self.assertEqual(scores[0]["n_mape"], "0")
        self.assertIn(rows[1]["status"], {"missing_binary_calibration", "binary_calibration_not_implemented"})
        self.assertFalse(rows[1]["q1_pred_mol_kg"])

    def test_tabulated_upper_bound_is_unscored(self):
        states = self.root/"outside.csv"
        states.write_text("T_K,P_bar_abs,y1,q1_ref_mol_kg\n300,500,.5,1.0\n", encoding="utf-8")
        rows, scores = self.run_predict(states, "--workflow", "IAST_tabulated")
        self.assertEqual(rows[0]["status"], "outside_pure_range")
        self.assertEqual(rows[0]["outside_pure_range"], "true")
        self.assertEqual(rows[0]["q1_pred_mol_kg"], "")
        self.assertEqual(scores[0]["n_mae"], "0")


    def test_provider_gets_only_its_binary_calibration(self):
        received = []

        def train(key, pure, calibration=None):
            received.append((key, pure, calibration))
            return lambda partial_f: (float(partial_f[0]), float(partial_f[1]), False)

        mod = SimpleNamespace(train=train)
        with patch("mixture_isotherms.cli.providers", return_value={"EL_free":mod, "RAST_T":mod}):
            rows, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "EL_free", "--workflow", "RAST_T",
                                       "--calibration", str(EXAMPLE/"calibration.csv"))
        self.assertEqual(len(received), 2)
        self.assertIsNone(received[0][2])
        pf, loads = received[1][2]
        self.assertEqual(pf.shape, (10, 2))
        self.assertEqual(loads.shape, (10, 2))
        np.testing.assert_allclose(pf[0], [.08*.15,.08*.85])
        self.assertTrue(np.isfinite(loads).all())
        self.assertEqual(received[1][1][0][0].shape, (14,))
        self.assertEqual(rows[0]["n_binary_states_supplied"], "0")
        self.assertEqual(rows[1]["n_binary_states_supplied"], "10")

    def test_overlap_rejected_even_when_ids_and_rounding_differ(self):
        states = self.root/"near.csv"
        states.write_text("state_id,T_K,P_bar_abs,y1\nnew-row,300.000004,0.08000004,0.15000002\n", encoding="utf-8")
        error = io.StringIO()
        with patch("mixture_isotherms.cli.providers", return_value={"RAST_T": object()}), redirect_stderr(error):
            with self.assertRaises(SystemExit):
                self.run_predict(states,"--workflow","RAST_T","--calibration",str(EXAMPLE/"calibration.csv"))
        self.assertIn("overlaps evaluation state new-row", error.getvalue())
        self.assertFalse((self.root/"result.csv").exists())

    def test_component_calibration_required_and_never_read_from_evaluation(self):
        mod = SimpleNamespace(train=lambda *args, **kwargs: self.fail("Unexpected training"))
        with patch("mixture_isotherms.cli.providers", return_value={"RAST_T":mod}):
            rows, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "RAST_T", "--workflow", "BET_free")
            self.assertEqual(rows[0]["status"], "missing_binary_calibration")
            self.assertEqual(rows[1]["status"], "paper_replay_only")
            error = io.StringIO()
            with redirect_stderr(error), self.assertRaises(SystemExit):
                self.run_predict(EXAMPLE/"states.csv", "--workflow", "RAST_T", "--calibration", str(EXAMPLE/"validation.csv"))
            self.assertIn("needs both q1_ref_mol_kg and q2_ref_mol_kg", error.getvalue())

    def test_chen_area_ratios(self):
        seen = []
        def train(key, pure, calibration=None, area_ratios=None):
            seen.append((key, tuple(area_ratios)))
            return lambda f: (0.1,0.2,False)
        with patch("mixture_isotherms.cli.providers", return_value={"Chen_gL_predictive": SimpleNamespace(train=train)}):
            r, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "Chen_gL_predictive")
            self.assertEqual(r[0]["status"], "requires_area_ratios")
            r, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "Chen_gL_predictive", "--area-ratios", "0.9", "1.1")
            self.assertEqual(r[0]["status"], "ok")
            self.assertEqual(seen, [("Chen_gL_predictive", (0.9,1.1))])

    def test_swapped_components_and_mixed_materials(self):
        for field, value in (("material", "other-solid"), ("component_1", "CH4")):
            path = self.root/"mislabeled.csv"
            path.write_text(f"T_K,P_bar_abs,y1,{field}\n300,1,0.2,{value}\n", encoding="utf-8")
            error = io.StringIO()
            with redirect_stderr(error), self.assertRaises(SystemExit):
                self.run_predict(path, "--workflow", "IAST_L")
            self.assertIn(f"{field} differs between inputs", error.getvalue())

    def test_optional_labels_inferred_from_states(self):
        for n in (1, 2):
            inp = records(EXAMPLE/f"pure_{n}.csv")
            with (self.root/f"pure_{n}.csv").open("w", encoding="utf-8", newline="") as stream:
                out = csv.DictWriter(stream, fieldnames=["T_K","f_bar","q_mol_kg"], extrasaction="ignore")
                out.writeheader()
                out.writerows(inp)
        states = self.root/"state-labels.csv"
        states.write_text("T_K,P_bar_abs,y1,material,component_1,component_2\n300,1,.2,test,A,B\n",encoding="utf-8")
        out = self.root/"pred.csv"
        main(["predict", "--pure-1", str(self.root/"pure_1.csv"), "--pure-2", str(self.root/"pure_2.csv"),
              "--states", str(states), "--output", str(out), "--workflow", "IAST_L"])
        result = records(out)[0]
        self.assertEqual([result[k] for k in ("material","component_1","component_2")], ["test","A","B"])

    def test_common_comparison_reads_saved_predictions(self):
        output = self.root/"common.csv"
        prediction, _ = self.run_predict(EXAMPLE/"validation.csv", "--workflow", "DSL_free_aligned",
                                         "--workflow", "IAST_L", "--comparison", str(output))
        self.assertEqual(len(prediction), 8)
        common = records(output)
        self.assertEqual({r["workflow"] for r in common}, {"DSL_free_aligned", "IAST_L"})
        error = io.StringIO()
        with redirect_stderr(error), self.assertRaises(SystemExit):
            self.run_predict(EXAMPLE/"validation.csv", "--workflow", "IAST_L", "--comparison", str(self.root/"result.csv"))
        self.assertIn("Output paths must differ", error.getvalue())
