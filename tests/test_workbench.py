import io
import json
import re
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from mixture_isotherms import __version__
from mixture_isotherms.cli import main
from mixture_isotherms.workbench import PYODIDE_URL, build_workbench, examples

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "src" / "mixture_isotherms"


def config_of(page):
    match = re.search(r'<script id="mixisobench-config" type="application/json">(.*?)</script>', page, re.S)
    return json.loads(match.group(1))


class WorkbenchPage(unittest.TestCase):
    def test_page_carries_the_package_and_the_example(self):
        page = build_workbench()
        self.assertTrue(page.startswith("<!DOCTYPE html>"))
        self.assertNotIn("__MIXISOBENCH", page)
        config = config_of(page)
        self.assertEqual(config["version"], __version__)
        self.assertEqual(config["pyodide"], PYODIDE_URL)
        modules = {path.name for path in PACKAGE.glob("*.py")} - {"workbench.py"}
        self.assertEqual({name.split("/")[-1] for name in config["package"] if name.endswith(".py")}, modules)
        for name, text in config["package"].items():
            self.assertEqual(text, (ROOT / "src" / name).read_text(encoding="utf-8"), name)
        self.assertIn("mixture_isotherms/data/workflows.csv", config["package"])
        self.assertEqual(config["examples"], examples())
        self.assertEqual([entry["id"] for entry in config["examples"]], ["calf20-co2-n2", "synthetic"])
        for entry in config["examples"]:
            self.assertTrue({"pure_1", "pure_2"} <= set(entry["files"]), entry["id"])
            self.assertTrue(entry["title"] and entry["note"], entry["id"])

    def test_bundled_examples_equal_the_documented_examples(self):
        listed = json.loads((PACKAGE / "app" / "example" / "examples.json").read_text(encoding="utf-8"))
        for entry in listed:
            for name in entry["files"].values():
                self.assertEqual((PACKAGE / "app" / "example" / entry["folder"] / name).read_bytes(),
                                 (ROOT / "examples" / entry["folder"] / name).read_bytes(), f"{entry['folder']}/{name}")

    def test_measured_example_runs(self):
        from mixture_isotherms.web import Session
        tables = examples()[0]["files"]
        session = Session(tables["pure_1"], tables["pure_2"], states=tables["states"])
        self.assertEqual(session.temperatures(), [298.15, 303.15, 313.15, 333.15, 353.15])
        self.assertEqual(session.labels["material"], "structured CALF-20")
        shown = session.info()["isotherms"]
        self.assertEqual([[iso["T"] for iso in gas] for gas in shown],
                         [[298.15, 303.15, 313.15, 323.15, 333.15, 353.15, 373.15], [298.15, 303.15, 313.15, 333.15, 353.15]])
        self.assertEqual([iso["T"] for iso in shown[0] if not iso["shared"]], [323.15, 373.15])
        self.assertTrue(all(iso["shared"] for iso in shown[1]))
        self.assertEqual(sum(len(iso["f"]) for iso in shown[0]), 468)
        self.assertEqual(sum(len(iso["f"]) for iso in shown[1]), 128)
        scored = session.benchmark(["dsEL_P2", "DSL_common_EES", "IAST_DSL"])
        ranking = {row["workflow"]: row for row in scored["ranking"]}
        self.assertEqual(ranking["dsEL_P2"]["n_supported"], 7)
        # CO2 is predicted within a few percent. The weakly adsorbed N2 decides the ranking.
        self.assertLess(ranking["dsEL_P2"]["mape"]["q1"], 5)
        self.assertLess(ranking["DSL_common_EES"]["mape"]["q1"], 5)
        self.assertLess(ranking["dsEL_P2"]["mape"]["q2"], 15)
        self.assertGreater(ranking["DSL_common_EES"]["mape"]["q2"], 30)
        # IAST needs the pure N2 isotherm far above the measured pressures: every state is an extrapolation.
        self.assertFalse(ranking["IAST_DSL"]["in_common_group"])
        self.assertEqual(ranking["IAST_DSL"]["n_extrapolated"], 7)

    def test_pyodide_url_can_point_to_a_mirror(self):
        self.assertEqual(config_of(build_workbench("https://example.org/pyodide"))["pyodide"],
                         "https://example.org/pyodide/")

    def test_cli_writes_the_page(self):
        with tempfile.TemporaryDirectory() as folder:
            target = Path(folder) / "site" / "index.html"
            with redirect_stderr(io.StringIO()) as log:
                self.assertEqual(main(["app", "--no-open", "--output", str(target)]), 0)
            self.assertIn("index.html", log.getvalue())
            self.assertEqual(target.read_text(encoding="utf-8"), build_workbench())
            with self.assertRaises(SystemExit) as stop, redirect_stderr(io.StringIO()):
                main(["app", "--no-open", "--output", folder])
            self.assertEqual(stop.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
