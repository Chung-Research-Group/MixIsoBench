// The configuration that the Python builder (mixture_isotherms.workbench) puts into the page:
// version, Pyodide location, package source and the bundled example.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

export const PLACEHOLDER = "__MIXISOBENCH_CONFIG__";
const here = path.dirname(fileURLToPath(import.meta.url));
export const packageDir = path.resolve(here, "../../src/mixture_isotherms");

export function pythonConfig() {
  const read = (...parts) => fs.readFileSync(path.join(packageDir, ...parts), "utf8");
  const builder = read("workbench.py");
  const pick = (name) => builder.match(new RegExp(`^${name} = "([^"]+)"`, "m"))[1];
  const files = {};
  for (const name of fs.readdirSync(packageDir).sort())
    if (name.endsWith(".py") && name !== "workbench.py") files[`mixture_isotherms/${name}`] = read(name);
  files["mixture_isotherms/data/workflows.csv"] = read("data", "workflows.csv");
  return {
    version: read("__init__.py").match(/__version__ = "([^"]+)"/)[1],
    pyodide: pick("PYODIDE_URL"),
    repository: pick("REPOSITORY"),
    package: files,
    example: {
      pure_1: read("app", "example", "pure_1.csv"),
      pure_2: read("app", "example", "pure_2.csv"),
      states: read("app", "example", "validation.csv"),
      calibration: read("app", "example", "calibration.csv"),
    },
  };
}
