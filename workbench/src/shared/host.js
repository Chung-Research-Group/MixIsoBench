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
