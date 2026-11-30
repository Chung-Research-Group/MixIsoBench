import { useEffect, useRef, useState } from "react";

export function ticksLinear(lo, hi, n = 5) {
  const span = hi - lo;
  if (!(span > 0)) return [lo];
  const raw = span / n;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const e = raw / mag;
  const step = mag * (e >= 7.5 ? 10 : e >= 3.5 ? 5 : e >= 1.5 ? 2 : 1);
  const out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}

export function ticksLog(lo, hi) {
  let out = [];
  for (let e = Math.ceil(Math.log10(lo) - 1e-9); e <= Math.floor(Math.log10(hi) + 1e-9); e++) out.push(Math.pow(10, e));
  if (out.length < 2) {
    out = [];
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++)
      for (const m of [1, 2, 5]) {
        const v = m * Math.pow(10, e);
        if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v);
      }
  }
  return out;
}

export const tickText = (v) =>
  v === 0 ? "0" : Math.abs(v) >= 1e4 || Math.abs(v) < 1e-3 ? v.toExponential(0).replace("e+", "e") : String(+v.toPrecision(3));

export function scaler(domain, range, log) {
  const a = log ? Math.log10(domain[0]) : domain[0];
  const b = log ? Math.log10(domain[1]) : domain[1];
  return (v) => range[0] + (((log ? Math.log10(v) : v) - a) / (b - a || 1)) * (range[1] - range[0]);
}

export function colorAt(stops, t) {
  const u = Math.max(0, Math.min(1, t)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(u));
  const f = u - i;
  return "rgb(" + stops[i].map((c, k) => Math.round(c + (stops[i + 1][k] - c) * f)).join(",") + ")";
}

// Width of an element, updated when it resizes.
export function useWidth(initial = 420) {
  const ref = useRef(null);
  const [width, setWidth] = useState(initial);
  useEffect(() => {
    const node = ref.current;
    if (!node) return undefined;
    const measure = () => setWidth(Math.max(240, Math.floor(node.getBoundingClientRect().width)));
    measure();
    if (typeof ResizeObserver === "undefined") {
      window.addEventListener("resize", measure);
      return () => window.removeEventListener("resize", measure);
    }
    const observer = new ResizeObserver(measure);
    observer.observe(node);
    return () => observer.disconnect();
  }, []);
  return [ref, width];
}

export const COLORS = { c1: "#1f7fd6", c2: "#c47a00", ref: "#12a46f", ink: "#18212c", faint: "#b8c2ce", rule: "#9aa5b3", grid: "#e9edf2" };
export const STOPS = {
  c1: [[247, 251, 255], [158, 202, 245], [47, 127, 214], [13, 43, 94]],
  c2: [[255, 251, 240], [252, 214, 130], [214, 137, 16], [102, 55, 0]],
  spread: [[250, 246, 250], [233, 178, 200], [199, 68, 110], [92, 15, 58]],
};
