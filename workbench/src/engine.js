import workerSource from "./worker.js?raw";

// Start the Python worker and return call(method, args, onProgress) plus the boot promise.
// Nothing here throws: a page that cannot start a worker gets a rejected boot promise.
export function createEngine(config, onStatus) {
  const pending = new Map();
  let seq = 0;
  let worker;
  try {
    worker = new Worker(URL.createObjectURL(new Blob([workerSource], { type: "text/javascript" })));
  } catch (err) {
    const failed = Promise.reject(new Error(`this page cannot start a web worker here (${(err && err.message) || err})`));
    failed.catch(() => {});
    return { call: () => failed, ready: failed };
  }
  worker.onmessage = (event) => {
    const message = event.data;
    const entry = pending.get(message.id);
    if (!entry) return;
    if (message.progress) {
      if (entry.onProgress) entry.onProgress(message.progress);
      return;
    }
    pending.delete(message.id);
    if (message.error) entry.reject(new Error(message.error));
    else entry.resolve(message.result);
  };
  worker.onerror = (event) => {
    if (event && event.preventDefault) event.preventDefault();
    const reason = new Error((event && event.message) || "the web worker was blocked");
    for (const entry of pending.values()) entry.reject(reason);
    pending.clear();
  };
  const call = (method, args, onProgress) =>
    new Promise((resolve, reject) => {
      const id = ++seq;
      pending.set(id, { resolve, reject, onProgress });
      worker.postMessage({ id, method, args });
    });
  const ready = call("boot", { pyodide: new URL(config.pyodide, window.location.href).href, files: config.package }, (p) => onStatus(p.label));
  return { call, ready };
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
