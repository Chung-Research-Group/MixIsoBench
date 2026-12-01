// Run each workflow of the workbench catalog in Pyodide without a browser, as the web worker does.
// The Python side is pyodide_check.py; its docstring gives the steps of the comparison with CPython.
//
//   node scripts/pyodide-check.mjs --pyodide <folder with pyodide.mjs and the packages> --out pyodide.json
//        [--case synthetic] [--workflow IAST_L] ...
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";
import { pythonConfig } from "./python-config.mjs";

const here = path.dirname(fileURLToPath(import.meta.url));
const options = { case: [], workflow: [] };
const argv = process.argv.slice(2);
for (let i = 0; i < argv.length; i += 2) {
  const key = argv[i].replace(/^--/, "");
  if (!(key in options) && !["pyodide", "out"].includes(key)) throw new Error(`Unknown option ${argv[i]}`);
  if (Array.isArray(options[key])) options[key].push(argv[i + 1]);
  else options[key] = argv[i + 1];
}
if (!options.pyodide || !options.out) throw new Error("Give --pyodide <folder> and --out <file>");

const folder = path.resolve(options.pyodide);
const { loadPyodide } = await import(pathToFileURL(path.join(folder, "pyodide.mjs")).href);
const started = Date.now();
const py = await loadPyodide({ indexURL: folder + path.sep });
await py.loadPackage(["numpy", "scipy"]);
const config = pythonConfig();
for (const [name, text] of Object.entries(config.package)) {
  const target = "/mixisobench/" + name;
  py.FS.mkdirTree(target.slice(0, target.lastIndexOf("/")));
  py.FS.writeFile(target, text);
}
py.FS.mkdirTree("/check");
py.FS.writeFile("/check/pyodide_check.py", fs.readFileSync(path.join(here, "pyodide_check.py"), "utf8"));
py.globals.set("examples_json", JSON.stringify(config.examples));
py.runPython(
  'import json, sys, numpy, scipy\nsys.path.insert(0, "/mixisobench")\nsys.path.insert(0, "/check")\n' +
    "import pyodide_check\nchecker = pyodide_check.Checker(json.loads(examples_json))",
);
const versions = py.runPython("f'Python {sys.version.split()[0]}, numpy {numpy.__version__}, scipy {scipy.__version__}'");
console.log(`${versions}; loaded in ${((Date.now() - started) / 1000).toFixed(1)} s`);

const checker = py.globals.get("checker");
const cases = py.runPython("[c[0] for c in pyodide_check.CASES]").toJs();
const results = [];
for (const id of cases) {
  if (options.case.length && !options.case.includes(id)) continue;
  for (const entry of JSON.parse(checker.open_case(id))) {
    if (options.workflow.length && !options.workflow.includes(entry.workflow)) continue;
    if (entry.missing.length) {
      results.push({ case: id, workflow: entry.workflow, skipped: entry.missing.join("; ") });
      continue;
    }
    const cpu = process.cpuUsage();
    const result = JSON.parse(checker.run(entry.workflow));
    const used = process.cpuUsage(cpu);
    // Processor time of Node: Pyodide measures elapsed time with time.process_time.
    result.t_cpu = (used.user + used.system) / 1e6;
    results.push(result);
    console.log(`${id} ${entry.workflow}: ${result.t_total.toFixed(2)} s ${result.error.slice(0, 160)}`);
    fs.writeFileSync(options.out, JSON.stringify(results));
  }
}
fs.writeFileSync(options.out, JSON.stringify(results));
console.log(`${results.length} results in ${options.out}; ${((Date.now() - started) / 1000).toFixed(0)} s`);
