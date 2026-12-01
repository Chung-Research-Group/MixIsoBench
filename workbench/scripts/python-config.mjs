// The configuration that the Python builder (mixture_isotherms.workbench) puts into the page:
// version, Pyodide location, package source and the bundled example.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

export const PLACEHOLDER = "__MIXISOBENCH_CONFIG__";
const here = path.dirname(fileURLToPath(import.meta.url));
export const packageDir = path.resolve(here, "../../src/mixture_isotherms");

// The .py files of the package, also in subfolders, as paths relative to the package with "/" separators.
function pythonFiles(parts = []) {
  const found = [];
  for (const entry of fs.readdirSync(path.join(packageDir, ...parts), { withFileTypes: true })) {
    if (entry.isDirectory()) {
      if (entry.name !== "__pycache__") found.push(...pythonFiles([...parts, entry.name]));
    } else if (entry.name.endsWith(".py")) found.push([...parts, entry.name].join("/"));
  }
  return found;
}

export function pythonConfig() {
  const read = (...parts) => fs.readFileSync(path.join(packageDir, ...parts), "utf8");
  const builder = read("workbench.py");
  const pick = (name) => builder.match(new RegExp(`^${name} = "([^"]+)"`, "m"))[1];
  const files = {};
  for (const name of pythonFiles().sort())
    if (name !== "workbench.py") files[`mixture_isotherms/${name}`] = read(...name.split("/"));
  files["mixture_isotherms/data/workflows.csv"] = read("data", "workflows.csv");
  return {
    version: read("__init__.py").match(/__version__ = "([^"]+)"/)[1],
    pyodide: pick("PYODIDE_URL"),
    repository: pick("REPOSITORY"),
    package: files,
    examples: JSON.parse(read("app", "example", "examples.json")).map((entry) => ({
      id: entry.id,
      title: entry.title,
      source: entry.source,
      url: entry.url,
      note: entry.note,
      temperature_fit: Boolean(entry.temperature_fit),
      files: Object.fromEntries(Object.entries(entry.files).map(([key, name]) => [key, read("app", "example", entry.folder, name)])),
    })),
  };
}
