"""Build the browser workbench as one self-contained HTML file.

The page carries this package's source and runs it with Pyodide in a web
worker, so the workbench computes with the same code as the command line.
Only the Pyodide runtime, numpy and scipy are fetched from the network.
"""

import json
from importlib.resources import files
from pathlib import Path

from . import __version__

PYODIDE_URL = "https://cdn.jsdelivr.net/pyodide/v0.29.5/full/"
REPOSITORY = "https://github.com/Chung-Research-Group/MixIsoBench"
EXAMPLE = {"pure_1": "pure_1.csv", "pure_2": "pure_2.csv", "states": "validation.csv",
           "calibration": "calibration.csv"}
_PLACEHOLDER = "__MIXISOBENCH_CONFIG__"


def package_sources():
    """Source files the page needs, keyed by their path below the import root."""
    root = files("mixture_isotherms")
    sources = {f"mixture_isotherms/{item.name}": item.read_text(encoding="utf-8")
               for item in sorted(root.iterdir(), key=lambda entry: entry.name)
               if item.name.endswith(".py") and item.name != "workbench.py"}
    sources["mixture_isotherms/data/workflows.csv"] = root.joinpath("data", "workflows.csv").read_text(encoding="utf-8")
    return sources


def build_workbench(pyodide_url=None):
    """Return the workbench page as text."""
    url = pyodide_url or PYODIDE_URL
    if not url.endswith("/"):
        url += "/"
    app = files("mixture_isotherms").joinpath("app")
    template = app.joinpath("workbench.html").read_text(encoding="utf-8")
    if template.count(_PLACEHOLDER) != 1:
        raise ValueError("The workbench template must contain the configuration placeholder once")
    config = {
        "version": __version__, "pyodide": url, "repository": REPOSITORY, "package": package_sources(),
        "example": {key: app.joinpath("example", name).read_text(encoding="utf-8") for key, name in EXAMPLE.items()},
    }
    # Keep the JSON inert inside a script element.
    return template.replace(_PLACEHOLDER, json.dumps(config, ensure_ascii=False).replace("<", "\\u003c"))


def write_workbench(path, pyodide_url=None):
    """Write the workbench page and return its path."""
    path = Path(path)
    if path.is_dir():
        raise ValueError(f"{path} is a directory; name the HTML file to write")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(build_workbench(pyodide_url), encoding="utf-8")
    return path
