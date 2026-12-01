import workerSource from "./worker.js?raw";

const pause = () => new Promise((resolve) => setTimeout(resolve, 0));
const message = (err) => String((err && err.message) || err);

// Python in a web worker. The page stays responsive during a run.
function startWorker(base, files, onStatus) {
  const pending = new Map();
  let seq = 0;
  const worker = new Worker(URL.createObjectURL(new Blob([workerSource], { type: "text/javascript" })));
  worker.onmessage = (event) => {
    const data = event.data;
    const entry = pending.get(data.id);
    if (!entry) return;
    if (data.progress) {
      if (entry.onProgress) entry.onProgress(data.progress);
      return;
    }
    pending.delete(data.id);
    if (data.error) entry.reject(new Error(data.error));
    else entry.resolve(data.result);
  };
  const fail = (reason) => {
    for (const entry of pending.values()) entry.reject(reason);
    pending.clear();
  };
  worker.onerror = (event) => {
    if (event && event.preventDefault) event.preventDefault();
    fail(new Error((event && event.message) || "the web worker was blocked"));
  };
  const call = (method, args, onProgress) =>
    new Promise((resolve, reject) => {
      const id = ++seq;
      pending.set(id, { resolve, reject, onProgress });
      worker.postMessage({ id, method, args });
    });
  // End the worker. Its calls reject with the reason.
  const stop = (reason) => {
    worker.terminate();
    fail(reason || new Error("Stopped"));
  };
  return { kind: "worker", call, stop, busy: () => pending.size > 0, ready: call("boot", { pyodide: base, files }, (p) => onStatus(p.label)) };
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
    throw new Error(`no download from ${base} (${message(err)})`);
  }
  if (!response.ok) throw new Error(`${base}pyodide-lock.json answered ${response.status}`);
}

// Settle with the work, or reject when a download or WebAssembly failure escapes from it.
function guarded(work) {
  return new Promise((resolve, reject) => {
    const escaped = (event) => {
      const reason = message(event.reason);
      if (/fetch|network|load failed|wasm|webassembly|abort/i.test(reason)) reject(new Error(reason));
    };
    window.addEventListener("unhandledrejection", escaped);
    work()
      .then(resolve, reject)
      .finally(() => window.removeEventListener("unhandledrejection", escaped));
  });
}

// Python on the page, for a viewer that has no worker thread. The driver runs each call in time slices,
// so the page can draw the progress between two slices. One fit is one slice.
async function startOnPage(base, files, onStatus) {
  onStatus("Loading Python");
  if (typeof window.loadPyodide !== "function")
    await new Promise((resolve, reject) => {
      const script = document.createElement("script");
      script.src = base + "pyodide.js";
      script.onload = resolve;
      script.onerror = () => reject(new Error(`the page did not load ${script.src}`));
      document.head.append(script);
    });
  await reach(base);
  const py = await guarded(() => window.loadPyodide({ indexURL: base }));
  onStatus("Loading numpy and scipy");
  await guarded(() => py.loadPackage(["numpy", "scipy"]));
  onStatus("Loading MixIsoBench");
  for (const name of Object.keys(files)) {
    const path = "/mixisobench/" + name;
    py.FS.mkdirTree(path.slice(0, path.lastIndexOf("/")));
    py.FS.writeFile(path, files[name]);
  }
  py.runPython('import sys\nsys.path.insert(0, "/mixisobench")\nfrom mixture_isotherms import web as _web');
  const begin = py.runPython("_web.start");
  const step = py.runPython("_web.step");
  let queue = Promise.resolve();
  let waiting = 0;
  let stopped = 0;
  const run = async (method, args, onProgress, generation) => {
    if (generation !== stopped) throw new Error("Stopped");
    begin(method, JSON.stringify(args || {}), (done, total, label) => {
      if (onProgress) onProgress({ done, total, label });
    });
    for (;;) {
      const out = JSON.parse(step(60));
      if (out.done) {
        if (out.result && out.result.error) throw new Error(out.result.error);
        return out.result;
      }
      await pause();
      if (generation !== stopped) throw new Error("Stopped");
    }
  };
  const call = (method, args, onProgress) => {
    const generation = stopped;
    waiting += 1;
    const result = queue.then(() => run(method, args, onProgress, generation)).finally(() => (waiting -= 1));
    queue = result.catch(() => {});
    return result;
  };
  // A stop takes effect between two slices: the running call and the calls behind it reject. The session stays open.
  const stop = () => {
    stopped += 1;
  };
  return { kind: "page", call, stop, busy: () => waiting > 0, info: { python: py.runPython("sys.version.split()[0]"), version: py.runPython("_web.__version__") } };
}

// Start Python and return call(method, args, onProgress), stop() and the boot promise.
// A worker is the first choice. If the viewer blocks it, Python runs on the page.
// Nothing here throws: a page that cannot start Python gets a rejected boot promise.
export function createEngine(config, onStatus) {
  let active = null;
  let opened = null; // the arguments of the last "open" call that succeeded
  const boot = async () => {
    const base = new URL(config.pyodide, window.location.href).href;
    let blocked = "";
    let worker = null;
    try {
      worker = startWorker(base, config.package, onStatus);
      const info = await worker.ready;
      active = worker;
      return { ...info, mode: "worker" };
    } catch (err) {
      blocked = message(err);
      if (worker) worker.stop();
    }
    try {
      const page = await startOnPage(base, config.package, onStatus);
      active = page;
      return { ...page.info, mode: "page" };
    } catch (err) {
      throw new Error(`${message(err)} (web worker: ${blocked})`);
    }
  };
  const ready = boot();
  ready.catch(() => {});
  let usable = ready;
  const call = (method, args, onProgress) => {
    const result = usable.then(() => active.call(method, args, onProgress));
    if (method === "open") result.then(() => (opened = args), () => {});
    return result;
  };
  // Stop the running call. Its promise and the calls behind it reject with the message "Stopped".
  // A worker cannot stop inside a fit, so a new worker replaces it and opens the last tables again.
  // The results of earlier calls (an analysis) are not kept. Returns false if no call was running.
  const stop = () => {
    if (!active || !active.busy()) return false;
    active.stop(new Error("Stopped"));
    if (active.kind === "page") return true;
    const base = new URL(config.pyodide, window.location.href).href;
    const worker = startWorker(base, config.package, () => {});
    const tables = opened;
    active = worker;
    usable = worker.ready.then(() => (tables ? worker.call("open", tables).catch(() => null) : null));
    usable.catch(() => {});
    return true;
  };
  return { call, stop, ready };
}

/* A page hosted as a Claude artifact saves files through the host. Elsewhere window.claude does not exist. */
// The host object differs between viewers, so every access is guarded and nothing runs at import time.
function hostUse(name) {
  try {
    const host = window.claude;
    if (!host || typeof host.use !== "function") return Promise.resolve(null);
    return Promise.resolve(host.use(name)).catch(() => null);
  } catch (err) {
    return Promise.resolve(null);
  }
}
let hostDownloads = null;

// Save a text file. Returns the text if the page cannot start a download, so the caller can show it.
export async function saveText(filename, text) {
  if (!hostDownloads) hostDownloads = hostUse("downloads");
  const downloads = await Promise.race([hostDownloads, new Promise((resolve) => setTimeout(() => resolve(null), 3000))]);
  if (downloads) {
    try {
      await downloads.save({ filename, data: text });
      return null;
    } catch (err) {
      if (err && (err.code === "declined" || err.code === "rate_limited")) return null;
    }
  }
  let embedded = true;
  try {
    embedded = window.self !== window.top;
  } catch (err) {
    /* a cross-origin parent: embedded */
  }
  if (embedded) return text;
  try {
    const link = document.createElement("a");
    link.href = URL.createObjectURL(new Blob([text], { type: "text/csv" }));
    link.download = filename;
    document.body.append(link);
    link.click();
    link.remove();
    return null;
  } catch (err) {
    return text;
  }
}

export function offerDesktopInstall(onAvailable) {
  hostUse("desktop")
    .then(async (desktop) => {
      if (!desktop) return;
      if (desktop.app && desktop.app.dock) {
        const image = new Image();
        image.src = document.querySelector("link[rel=icon]").href;
        await image.decode();
        const canvas = document.createElement("canvas");
        canvas.width = canvas.height = 256;
        canvas.getContext("2d").drawImage(image, 0, 0, 256, 256);
        await desktop.app.dock.setIcon(canvas.toDataURL("image/png"));
      } else if (desktop.install && (await desktop.install.state()) === "available") {
        onAvailable(() => desktop.install.request().catch(() => {}));
      }
    })
    .catch(() => {});
}
