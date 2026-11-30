import workerSource from "./worker.js?raw";

// Start the Python worker and return call(method, args, onProgress) plus the boot promise.
export function createEngine(config, onStatus) {
  const worker = new Worker(URL.createObjectURL(new Blob([workerSource], { type: "text/javascript" })));
  const pending = new Map();
  let seq = 0;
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
  const call = (method, args, onProgress) =>
    new Promise((resolve, reject) => {
      const id = ++seq;
      pending.set(id, { resolve, reject, onProgress });
      worker.postMessage({ id, method, args });
    });
  const ready = call("boot", { pyodide: new URL(config.pyodide, window.location.href).href, files: config.package }, (p) => onStatus(p.label));
  worker.onerror = (event) => {
    for (const entry of pending.values()) entry.reject(new Error(event.message || "worker error"));
    pending.clear();
  };
  return { call, ready };
}

/* A page hosted as a Claude artifact saves files through the host. Elsewhere window.claude does not exist. */
const hostUse = (name) => (window.claude && window.claude.use ? window.claude.use(name).catch(() => null) : Promise.resolve(null));
const hostDownloads = hostUse("downloads");

// Save a text file. Returns the text if the page cannot start a download, so the caller can show it.
export async function saveText(filename, text) {
  const downloads = await Promise.race([hostDownloads, new Promise((resolve) => setTimeout(() => resolve(null), 3000))]);
  if (downloads) {
    try {
      await downloads.save({ filename, data: text });
      return null;
    } catch (err) {
      if (err && (err.code === "declined" || err.code === "rate_limited")) return null;
    }
  }
  if (window.self !== window.top) return text;
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([text], { type: "text/csv" }));
  link.download = filename;
  document.body.append(link);
  link.click();
  link.remove();
  return null;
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
