// Web worker: runs the MixIsoBench package with Pyodide. Loaded as text and started from a blob URL,
// so the page works as one file. Messages: {id, method, args} in; {id, progress | result | error} out.
let py = null;
let pyCall = null;
function post(id, body) {
  self.postMessage(Object.assign({ id }, body));
}
async function boot(args, id) {
  const note = (label) => post(id, { progress: { done: 0, total: 0, label } });
  note("Loading Python");
  importScripts(args.pyodide + "pyodide.js");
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
