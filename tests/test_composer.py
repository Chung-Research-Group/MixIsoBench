import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from mixture_isotherms import cli, web
from mixture_isotherms.core import composer
from mixture_isotherms.cli import main
from mixture_isotherms.web import Session

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "synthetic"
STEP = 1e-4


def read(name):
    return (EXAMPLE / name).read_text(encoding="utf-8")


def response(model, f):
    """dq_i/dln f_j of a trained model by central differences."""
    out = np.empty((2, 2))
    for j in range(2):
        up, down = np.array(f, dtype=float), np.array(f, dtype=float)
        up[j] *= np.exp(STEP)
        down[j] *= np.exp(-STEP)
        out[:, j] = (np.array(model(up)[:2]) - np.array(model(down)[:2])) / (2 * STEP)
    return out


class ComposerParts(unittest.TestCase):
    def test_registered_combinations_resolve_to_registry_entries(self):
        registry = cli.catalog()
        for parts, workflow in composer.REGISTERED.items():
            with self.subTest(parts=parts):
                self.assertEqual(composer.resolve(*parts), (workflow, True))
                self.assertIn(workflow, registry)
        for rule in composer.RULES.values():
            self.assertIn(rule["template"], registry)

    def test_new_combinations_get_a_composed_id(self):
        self.assertEqual(composer.resolve("IAST", "DSL", "L", "free"), ("C-IAST-DSL-L-free", False))
        self.assertEqual(composer.parse("C-EXT-L-S-consistent"), ("EXT", "L", "S", "consistent"))
        self.assertTrue(composer.is_composed("C-IAST-T-tab-free"))
        self.assertFalse(composer.is_composed("IAST_T"))

    def test_invalid_combinations_raise(self):
        for parts in [("EXT", "DSL", "L", "free"), ("IAST", "L", "L", "joint"), ("XYZ", "L", "L", "free"),
                      ("IAST", "L", "Q", "free"), ("EDSL_PP", "DSL", "DSL", "free")]:
            with self.subTest(parts=parts), self.assertRaises(ValueError):
                composer.resolve(*parts)
        for key in ("C-IAST-L-free", "X-IAST-L-L-free", "C-IAST-L-L-free-extra"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                composer.parse(key)

    def test_options_list_every_rule(self):
        options = composer.options()
        self.assertEqual([r["key"] for r in options["rules"]], list(composer.RULES))
        self.assertEqual({p["key"] for p in options["pure"]}, set(composer.PURE))


class ComposedModels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.session = Session(read("pure_1.csv"), read("pure_2.csv"))
        cls.pure = cls.session.pure_data(300.0)
        cls.states = [np.array([p * y, p * (1 - y)]) for p in (0.1, 1.0, 4.0) for y in (0.2, 0.5, 0.8)]

    def test_composer_equals_the_registered_workflows(self):
        # The composer's own code for combinations that the registry has: the same fits and loadings.
        pairs = [("C-IAST-DSL-DSL-free", "IAST_DSL"), ("C-IAST-L-L-free", "IAST_L"), ("C-IAST-S-S-free", "IAST_S"),
                 ("C-IAST-T-T-free", "IAST_T"), ("C-IAST-tab-tab-free", "IAST_tabulated"),
                 ("C-EXT-L-L-free", "EL_free"), ("C-EXT-S-S-free", "LRC_free"),
                 ("C-EXT-L-L-consistent", "EL_common"), ("C-EXT-S-S-consistent", "LRC_consistent")]
        rows = [{"state_id": f"s{k}", "T_K": 300.0, "P_bar_abs": float(f.sum()), "y1": float(f[0] / f.sum())}
                for k, f in enumerate(self.states)]
        _, out = self.session.evaluate([w for _, w in pairs], rows)
        for key, workflow in pairs:
            with self.subTest(workflow=workflow):
                model = composer._train(key, self.pure)
                mine = np.array([model(f)[:2] for f in self.states])
                theirs = np.array([[float(r["q1_pred_mol_kg"] or "nan"), float(r["q2_pred_mol_kg"] or "nan")]
                                   for r in out if r["workflow"] == workflow])
                np.testing.assert_allclose(mine, theirs, rtol=1e-6, equal_nan=True)

    def test_pure_limits_follow_the_fit_of_each_gas(self):
        for key in ("C-IAST-DSL-L-free", "C-IAST-T-S-free", "C-EXT-L-S-free", "C-IAST-tab-DSL-free"):
            with self.subTest(key=key):
                model = composer.train(key, self.pure)
                kinds = composer.parse(key)[1:3]
                for gas, (f, q) in enumerate(self.pure):
                    alone = np.zeros(2)
                    alone[gas] = f[len(f) // 2]
                    got = model(alone)
                    self.assertEqual(got[1 - gas], 0.0)
                    if kinds[gas] == "tab":
                        self.assertAlmostEqual(got[gas], q[len(f) // 2], places=12)
                    else:
                        self.assertGreater(got[gas], 0.0)

    def test_tabulated_isotherm_gives_no_value_past_its_last_point(self):
        model = composer.train("C-IAST-tab-DSL-free", self.pure)
        last = self.pure[0][0][-1]
        q1, q2, outside = model([2 * last, 0.0])
        self.assertTrue(np.isnan(q1) and np.isnan(q2) and outside)
        q1, q2, outside = model([0.0, 2 * last])
        self.assertTrue(q2 > 0 and q1 == 0 and outside)

    def test_registered_combinations_are_not_trained_as_composed(self):
        with self.assertRaises(ValueError):
            composer.train("C-IAST-DSL-DSL-free", self.pure)

    def test_consistent_fit_gives_a_symmetric_response(self):
        model = composer.train("C-EXT-L-S-consistent", self.pure)
        (q1, _, n1), (q2, _, n2) = model.parameters
        self.assertAlmostEqual(q1 / n1, q2 / n2, places=12)
        free = composer.train("C-EXT-L-S-free", self.pure)
        (p1, _, m1), (p2, _, m2) = free.parameters
        self.assertGreater(abs(p1 / m1 - p2 / m2), 1e-2 * max(p1 / m1, p2 / m2))
        for f in self.states:
            with self.subTest(f=f):
                j = response(model, f)
                self.assertLess(abs(j[0, 1] - j[1, 0]), 1e-6 * np.abs(j).max())
                j = response(free, f)
                self.assertGreater(abs(j[0, 1] - j[1, 0]), 1e-3 * np.abs(j).max())

    def test_iast_with_different_pure_isotherms_is_symmetric(self):
        model = composer.train("C-IAST-DSL-L-free", self.pure)
        for f in self.states:
            with self.subTest(f=f):
                j = response(model, f)
                self.assertLess(abs(j[0, 1] - j[1, 0]), 1e-5 * np.abs(j).max())


class SessionWithComposedWorkflows(unittest.TestCase):
    def test_compose_screen_and_vote(self):
        session = Session(read("pure_1.csv"), read("pure_2.csv"))
        entry = session.compose("IAST", "DSL", "L", "free")
        self.assertEqual(entry["workflow"], "C-IAST-DSL-L-free")
        self.assertTrue(entry["composed"])
        self.assertFalse(entry["registered"])
        self.assertIn("C-IAST-DSL-L-free", [row["workflow"] for row in session.catalog()])
        same = session.compose("IAST", "DSL", "DSL", "free")
        self.assertEqual((same["workflow"], same["registered"], same["composed"]), ("IAST_DSL", True, False))

        def unequal(key, pure, calibration=None):     # competitive Langmuir with capacities 2 and 1: not symmetric
            def predict(f):
                d = 1 + f[0] + f[1]
                return 2 * f[0] / d, f[1] / d, False
            return predict

        session.available = {**session.available, "EL_free": SimpleNamespace(train=unequal)}
        session.analyze(["EL_free", "IAST_DSL", "C-IAST-DSL-L-free"], 300.0, np.geomspace(.05, 5., 5),
                        np.linspace(.1, .9, 5))
        report = session.report(floor=1e6)
        table = {row["workflow"]: row for row in report["table"]}
        self.assertGreater(table["EL_free"]["n_asymmetric"], 0)
        self.assertGreater(table["EL_free"]["max_asymmetry"], 0.1)
        self.assertTrue(table["EL_free"]["retained"])                 # the symmetry test is off by default
        self.assertEqual(table["IAST_DSL"]["n_asymmetric"], 0)
        self.assertEqual(table["C-IAST-DSL-L-free"]["n_asymmetric"], 0)
        voters = sum(report["forms"].values(), [])
        self.assertNotIn("C-IAST-DSL-L-free", voters)
        checked = session.report(floor=1e6, gibbs_check=True)
        table = {row["workflow"]: row for row in checked["table"]}
        self.assertFalse(table["EL_free"]["retained"])
        self.assertIn("Gibbs adsorption equation", "; ".join(table["EL_free"]["reasons"]))
        voting = session.report(floor=1e6, composed_votes=True)
        self.assertIn("C-IAST-DSL-L-free", voting["forms"]["Ideal adsorbed solution theory (IAST)"])

    def test_bridge(self):
        options = json.loads(web.call("composer_options"))
        self.assertIn("IAST", [r["key"] for r in options["rules"]])
        web.call("open", json.dumps({"pure_1": read("pure_1.csv"), "pure_2": read("pure_2.csv")}))
        entry = json.loads(web.call("compose", json.dumps({"rule": "EXT", "pure_1": "L", "pure_2": "S",
                                                           "fit": "consistent"})))
        self.assertEqual(entry["workflow"], "C-EXT-L-S-consistent")
        self.assertIn("error", json.loads(web.call("compose", json.dumps({"rule": "EXT", "pure_1": "DSL",
                                                                         "pure_2": "S", "fit": "free"}))))
        result = json.loads(web.call("analyze", json.dumps({
            "workflows": ["C-EXT-L-S-consistent", "IAST_L"], "temperature": 300, "pressures": [0.1, 1.0, 3.0],
            "y1": [0.2, 0.5, 0.8], "screening": {"floor": 10, "gibbs_check": True}})))
        self.assertEqual(result["reports"][0]["workflows"], ["C-EXT-L-S-consistent", "IAST_L"])
        self.assertTrue(result["reports"][0]["gibbs_check"])

    def test_command_line_takes_a_composed_id(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "predictions.csv"
            args = ["predict", "--pure-1", str(EXAMPLE / "pure_1.csv"), "--pure-2", str(EXAMPLE / "pure_2.csv"),
                    "--states", str(EXAMPLE / "validation.csv"), "--output", str(out),
                    "--workflow", "C-IAST-DSL-L-free", "--workflow", "C-IAST-DSL-DSL-free"]
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(args), 0)
            text = out.read_text(encoding="utf-8")
        self.assertIn("C-IAST-DSL-L-free", text)
        self.assertIn("IAST_DSL", text)
        self.assertNotIn("C-IAST-DSL-DSL-free", text)
        self.assertNotIn("No fresh-data fitting implementation", text)


if __name__ == "__main__":
    unittest.main()
