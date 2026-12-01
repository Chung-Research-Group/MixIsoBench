import csv
import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np

from mixture_isotherms.core import benchmark as b


class PaperBenchmarkTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.registry = b.workflow_registry()

    def synthetic_csv(self):
        out = io.StringIO()
        fields = [*b.SCORE_KEYS, "binary_calibration", *b.SCORE_FIELDS]
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        for m in b.MATERIALS:
            for j, (wf, label) in enumerate(self.registry.items()):
                for k, gas in enumerate(b.GASES):
                    writer.writerow(dict(
                        material=m, workflow=wf, component=gas,
                        binary_calibration=label["binary_calibration"],
                        grid_n=1 + 18*k, css_n=8 + 82*k,
                        grid_MAE_molkg=2*(j+k), css_MAE_molkg=100-j+k,
                        grid_MAPE_pct=200-j+k, css_MAPE_pct=3*j+k))
        return out.getvalue()

    def test_registry_preserves_named_archive_scopes(self):
        legacy = set(b.workflow_registry())
        primary = set(b.workflow_registry(extended=True))
        tested = set(b.workflow_registry(sensitivity=True))
        self.assertEqual(len(legacy), 44)
        self.assertEqual(primary - legacy, {"IAST_JS", "RAST_DSL_mNRTL"})
        self.assertEqual(tested - primary, {"MREL", "AHEL_uniform", "HIAS_binomial", "MR_MSL", "VSM_aNRTL"})
        self.assertTrue({"CAMT_GM", "RAST_DSL_SPD", "IAST_tabulated"}.isdisjoint(tested))
        self.assertEqual(set(b.workflow_registry(activity=True)) - tested, {"RAST_DSL_ABC", "RAST_DSL_vanLaar"})

    def test_activity_archive_uses_validated_source_rows(self):
        self.registry = b.workflow_registry(activity=True)
        path = self.folder / "scores.zip"
        with ZipFile(path, "w") as zipped:
            zipped.writestr("activity-models/component_scores_53.csv", self.synthetic_csv())
        records = b.read_scores(path, self.registry)
        self.assertEqual(len(records), 212)
        self.assertEqual(len(b.rank_workflows(records, self.registry, "GIS")), 53)

    def test_registry_and_equal_gas_weight(self):
        self.assertEqual(len(self.registry), 44)
        self.assertEqual(len({v["model_form"] for v in self.registry.values()}), 18)
        self.assertEqual(sum(v["binary_calibration"] == "true" for v in self.registry.values()), 4)
        csv_path = self.folder / "test.csv"
        csv_path.write_text(self.synthetic_csv(), encoding="utf-8")
        records = b.read_scores(csv_path, self.registry)
        ranked = b.rank_workflows(records, self.registry, "AFG", "mae", "mae")
        self.assertEqual(len(ranked), 44)
        self.assertEqual(ranked[0]["grid_MAE_molkg"], 1.0)
        self.assertEqual(ranked[0]["bed_rank"], 44)
        ranked_mape = b.rank_workflows(records, self.registry, "AFG")
        self.assertEqual(ranked_mape[0]["workflow"], ranked[-1]["workflow"])
        self.assertEqual(len(b.rank_workflows(records, self.registry, "GIS", group="pure")), 40)
        self.assertEqual(len(b.rank_workflows(records, self.registry, "GIS", group="binary")), 4)

    def test_archive_and_incomplete_rows(self):
        zipped = self.folder / "supplementary.zip"
        content = self.synthetic_csv()
        with ZipFile(zipped, "w") as z:
            z.writestr(b.archive.SCORES, content)
        self.assertEqual(len(b.read_scores(zipped, self.registry)), 176)
        csv_path = self.folder / "bad.csv"
        with self.subTest("missing row"):
            csv_path.write_text("\n".join(content.splitlines()[:-1]), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "176"):
                b.read_scores(csv_path, self.registry)
        with self.subTest("duplicate row"):
            csv_path.write_text(content + content.splitlines()[-1], encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "duplicate"):
                b.read_scores(csv_path, self.registry)

    def test_saved_node_replay_and_masks(self):
        a = b.archive
        # Deliberately reverse the archive route order to check identifier alignment.
        routes = list(reversed(self.registry))
        ref = np.ones((2, 2, 2))
        ref[:, 0, 0] = 0
        frontier = np.array([[0, 0], [0.5, 0]])
        q = np.broadcast_to(np.arange(44)[None, None, :, None], (2, 2, 44, 2))
        plane = io.BytesIO()
        np.savez(plane, pressures=[1., 2.], compositions=[0., .3], routes=routes,
                 qref=ref, frontier=frontier, reference_mask=frontier >= 1e-4,
                 q=q, status=np.zeros((2,2,44)), in_range=np.ones((2,2,44), dtype=bool))
        inner = io.BytesIO()
        with ZipFile(inner, "w") as z:
            z.writestr("grid/planes/AFG-1_T300K.npz", plane.getvalue())
        path = self.folder / "test.zip"
        with ZipFile(path, "w") as z:
            z.writestr(a.PREDICTIONS, inner.getvalue())
        with self.assertRaisesRegex(ValueError, "checksum"):
            a.replay(path, self.registry, "AFG", 300, 1., .3)
        with patch.object(a, "PREDICTIONS_SHA", hashlib.sha256(inner.getvalue()).hexdigest()):
            row = a.replay(path, self.registry, "AFG", 300, 1., 0.)[0]
            self.assertFalse(row["CO2_scored"])
            self.assertTrue(row["CH4_scored"])
            self.assertEqual(row["q_CH4_molkg"], 43)
            row = a.replay(path, self.registry, "AFG", 300, 1., .3)[0]
            self.assertTrue(row["binary_calibration_state"])
            self.assertFalse(row["CH4_scored"])
            with self.assertRaisesRegex(ValueError, "population boundary"):
                a.replay(path, self.registry, "AFG", 300, 2., 0.)
            with self.assertRaisesRegex(ValueError, "no exact"):
                a.replay(path, self.registry, "AFG", 300, 1., .2)


if __name__ == "__main__":
    unittest.main()
