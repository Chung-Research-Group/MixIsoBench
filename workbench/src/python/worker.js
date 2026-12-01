// Web worker: runs the MixIsoBench package with Pyodide. Loaded as text and started from a blob URL,
// so the page works as one file. Messages: {id, method, args} in; {id, progress | result | error} out.
let py = null;
let pyCall = null;
let booting = 0;
function post(id, body) {
  self.postMessage(Object.assign({ id }, body));
}
// Pyodide does not settle if WebAssembly or a download is blocked, so test both before it starts.
async function reach(base) {
  try {
    new WebAssembly.Module(new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0]));
  } catch (err) {
    throw new Error("WebAssembly is blocked here");
  }
  let response;
  try {
    response = await fetch(base + "pyodide-lock.json");
  } catch (err) {
    throw new Error("no download from " + base + " (" + String((err && err.message) || err) + ")");
  }
  if (!response.ok) throw new Error(base + "pyodide-lock.json answered " + response.status);
}
self.addEventListener("unhandledrejection", (event) => {
  if (booting) post(booting, { error: String((event.reason && event.reason.message) || event.reason) });
});
async function boot(args, id) {
  const note = (label) => post(id, { progress: { done: 0, total: 0, label } });
  note("Loading Python");
  booting = id;
  importScripts(args.pyodide + "pyodide.js");
  await reach(args.pyodide);
  py = await loadPyodide({ indexURL: args.pyodide });
  note("Loading numpy and scipy");
  await py.loadPackage(["numpy", "scipy"]);
  note("Loading MixIsoBench");
  for (const name of Object.keys(args.files)) {
    const path = "/mixisobench/" + name;
    py.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
    py.FS.writeFile(path, args.files[name]);
  }
  py.runPython('import sys\nsys.path.insert(0, "/mixisobench")\nfrom mixture_isotherms import web as _web');
  pyCall = py.runPython("_web.call");
  booting = 0;
  return { python: py.runPython("sys.version.split()[0]"), version: py.runPython("_web.__version__") };
}
self.onmessage = async (event) => {
  const { id, method, args } = event.data;
  try {
    if (method === "boot") {
      post(id, { result: await boot(args, id) });
      return;
    }
    const progress = (done, total, label) => post(id, { progress: { done, total, label } });
    const result = JSON.parse(pyCall(method, JSON.stringify(args || {}), progress));
    if (result && result.error) post(id, { error: result.error });
    else post(id, { result });
  } catch (err) {
    post(id, { error: String((err && err.message) || err) });
  }
};
