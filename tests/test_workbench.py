import io
import json
import re
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from mixture_isotherms import __version__
from mixture_isotherms.cli import main
from mixture_isotherms.workbench import EXAMPLE, PYODIDE_URL, build_workbench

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
        self.assertEqual(set(config["example"]), set(EXAMPLE))

    def test_bundled_example_equals_the_documented_example(self):
        for name in EXAMPLE.values():
            self.assertEqual((PACKAGE / "app" / "example" / name).read_bytes(),
                             (ROOT / "examples" / "synthetic" / name).read_bytes(), name)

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
