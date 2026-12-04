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
DEVELOPER = "Yongchul G. Chung"
_PLACEHOLDER = "__MIXISOBENCH_CONFIG__"


def _python_files(folder, prefix=""):
    """The .py files below a folder of the package, also in subfolders: (path relative to the package, file)."""
    for item in folder.iterdir():
        if item.is_dir():
            if item.name != "__pycache__":
                yield from _python_files(item, f"{prefix}{item.name}/")
        elif item.name.endswith(".py"):
            yield f"{prefix}{item.name}", item


def package_sources():
    """Source files the page needs, keyed by their path below the import root."""
    root = files("mixture_isotherms")
    sources = {f"mixture_isotherms/{name}": item.read_text(encoding="utf-8")
               for name, item in sorted(_python_files(root), key=lambda entry: entry[0])
               if name != "workbench.py"}
    sources["mixture_isotherms/data/workflows.csv"] = root.joinpath("data", "workflows.csv").read_text(encoding="utf-8")
    return sources


def examples():
    """The bundled examples, in the order of the page: id, title, source, url, note, the tables as text,
    and whether the example uses the pure-component fit with a temperature term."""
    folder = files("mixture_isotherms").joinpath("app", "example")
    listed = []
    for entry in json.loads(folder.joinpath("examples.json").read_text(encoding="utf-8")):
        tables = {key: folder.joinpath(entry["folder"], name).read_text(encoding="utf-8")
                  for key, name in entry["files"].items()}
        listed.append({**{key: entry[key] for key in ("id", "title", "source", "url", "note")}, "files": tables,
                       "temperature_fit": entry.get("temperature_fit") or False})
    return listed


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
        "version": __version__, "pyodide": url, "repository": REPOSITORY, "developer": DEVELOPER,
        "package": package_sources(),
        "examples": examples(),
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
