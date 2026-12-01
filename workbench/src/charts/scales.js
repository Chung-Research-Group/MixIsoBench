import { useEffect, useRef, useState } from "react";
import { mathWidth } from "./mathParse.js";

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

// Ticks of a logarithmic axis: the powers of ten, if the axis has two or more of them.
// A shorter axis needs three ticks or more: 1, 2 and 5 in each decade, then each multiple (2, 3, 4),
// then linear ticks (150, 200, 250, 300). The minor ticks (minorTicks) show the scale between them.
export function ticksLog(lo, hi) {
  if (!(lo > 0) || !(hi > lo)) return lo > 0 ? [lo] : [];
  const within = (v) => v >= lo * 0.999 && v <= hi * 1.001;
  const decade = (multiples) => {
    const out = [];
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++)
      for (const m of multiples) {
        const v = +(m * Math.pow(10, e)).toPrecision(12);
        if (within(v) && !out.some((t) => Math.abs(t - v) < 1e-9 * v)) out.push(v);
      }
    return out;
  };
  let out = [];
  for (let e = Math.ceil(Math.log10(lo) - 1e-9); e <= Math.floor(Math.log10(hi) + 1e-9); e++) out.push(+Math.pow(10, e).toPrecision(12));
  if (out.length >= 2) return out;
  out = decade([1, 2, 5]);
  if (out.length >= 3) return out;
  out = decade([1, 2, 3, 4, 5, 6, 7, 8, 9]);
  if (out.length >= 3 && out.length <= 7) return out;
  const linear = ticksLinear(lo, hi, 4).filter((v) => v > 0);
  return linear.length >= 2 ? linear : out;
}

// True if the value is a power of ten (0.01, 1, 100).
const isPower = (v) => v > 0 && Math.abs(Math.log10(v) - Math.round(Math.log10(v))) < 1e-9;
// True if the value is a one-digit multiple of a power of ten (0.02, 3, 500).
const isMultiple = (v) => {
  if (!(v > 0)) return false;
  const m = v / Math.pow(10, Math.floor(Math.log10(v) + 1e-9));
  return Math.abs(m - Math.round(m)) < 1e-6;
};

// Minor ticks of an axis. They have no text.
// - Logarithmic axis with powers of ten: 2 to 9 in each decade.
// - Logarithmic axis with one-digit multiples (1, 2, 5 or 1 to 9): the other multiples, or the half steps (1.5, 2.5).
// - Linear ticks: the midpoints between the major ticks.
export function minorTicks(domain, major, log) {
  const [lo, hi] = domain;
  const out = [];
  const add = (v) => {
    if (v >= lo * (log ? 0.999 : 1) - (log ? 0 : 1e-12) && v <= hi * (log ? 1.001 : 1) + (log ? 0 : 1e-12)) out.push(v);
  };
  if (log && major.length && major.every(isPower)) {
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e += 1) for (let m = 2; m <= 9; m += 1) add(m * Math.pow(10, e));
  } else if (log && major.length > 1 && major.every(isMultiple)) {
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e += 1)
      for (let m = 1; m <= 9; m += 1) add(m * Math.pow(10, e));
    const rest = out.filter((v) => !major.some((t) => Math.abs(t - v) < 1e-9 * v));
    if (rest.length) return rest;
    out.length = 0;
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e += 1) for (let m = 1; m <= 9; m += 1) add((m + 0.5) * Math.pow(10, e));
  } else if (major.length > 1) {
    let step = Infinity;
    for (let i = 1; i < major.length; i += 1) step = Math.min(step, Math.abs(major[i] - major[i - 1]));
    if (!(step > 0) || !Number.isFinite(step) || (hi - lo) / step > 200) return [];
    for (let v = major[0] - step / 2; v <= hi + step * 1e-9; v += step) if (!log || v > 0) add(v);
    for (let v = major[0] - step / 2; v >= lo - step * 1e-9; v -= step) if (!log || v > 0) add(v);
  }
  return out.filter((v, i) => !major.some((t) => Math.abs(t - v) < 1e-9 * Math.max(1e-300, Math.abs(v))) && out.indexOf(v) === i);
}

// Number of major ticks for an axis of this length in px: about one tick for each 70 px, 4 to 7 ticks.
// ticksLinear rounds the step to 1, 2 or 5, so the axis can get some ticks more or less.
export const tickCount = (length, room = 70) => Math.max(4, Math.min(7, Math.round(length / room)));

export const tickText = (v) =>
  v === 0 ? "0" : Math.abs(v) >= 1e4 || Math.abs(v) < 1e-3 ? v.toExponential(0).replace("e+", "e") : String(+v.toPrecision(3));

// Font sizes of the chart text in px. The charts use them to draw the text and to find the room that the text needs.
export const TEXT = { tick: 13.5, label: 15, legend: 13.5 };

// Number of decimals that a tick step needs: 0.5 gives 1, 0.25 gives 2, 20 gives 0.
export function stepDecimals(step) {
  if (!(step > 0) || !Number.isFinite(step)) return 0;
  for (let d = 0; d < 12; d += 1) {
    const scaled = step * Math.pow(10, d);
    if (Math.round(scaled) > 0 && Math.abs(scaled - Math.round(scaled)) < 1e-6 * scaled) return d;
  }
  return 12;
}

// A number with a fixed number of decimals and a real minus sign. Zero has no sign.
function fixed(value, decimals) {
  const text = Math.abs(value).toFixed(decimals);
  return (value < 0 && Number(text) !== 0 ? "\u2212" : "") + text;
}

// The text of the ticks of one axis, for MathText. All ticks of one axis have the same form.
// Linear axis: each tick has the same number of decimals. The tick step gives this number (step 0.5: 0.0, 0.5, 1.0).
//   If the largest tick is 10000 or more, or is less than 0.01, the axis gets one common factor (factor: "×10^{-3}")
//   and the ticks show the values divided by this factor.
// Logarithmic axis: powers of ten (10^{-2}, 10^{0}, 10^{1}). If the ticks are not all powers of ten (1, 2, 5),
//   each tick has the same number of decimals, or the form 2×10^{-5} if the values are less than 0.001 or 10000 or more.
// unit: text after each number, for example "%".
export function tickLabels(ticks, { log = false, unit = "" } = {}) {
  const none = { labels: ticks.map(() => ""), factor: "" };
  if (!ticks.length || ticks.some((t) => !Number.isFinite(t))) return none;
  if (log) {
    if (ticks.some((t) => !(t > 0))) return none;
    const exponents = ticks.map((t) => Math.log10(t));
    const power = (e) => `10^{${e < 0 ? "\u2212" : ""}${Math.abs(e)}}`;
    if (exponents.every((e) => Math.abs(e - Math.round(e)) < 1e-9)) return { labels: exponents.map((e) => power(Math.round(e)) + unit), factor: "" };
    // Not all ticks are powers of ten: decimals for three significant digits at most, the same for each tick.
    const digits = (values) => Math.max(0, ...values.map((v) => stepDecimals(+v.toPrecision(3))));
    if (Math.min(...ticks) >= 1e-3 && Math.max(...ticks) < 1e4) {
      const decimals = digits(ticks);
      return { labels: ticks.map((t) => fixed(t, decimals) + unit), factor: "" };
    }
    const floors = exponents.map((e) => Math.floor(e + 1e-9));
    const mantissas = ticks.map((t, i) => t / Math.pow(10, floors[i]));
    const decimals = digits(mantissas);
    return { labels: mantissas.map((m, i) => `${fixed(m, decimals)}×${power(floors[i])}${unit}`), factor: "" };
  }
  const top = Math.max(...ticks.map(Math.abs));
  let power = top > 0 ? Math.floor(Math.log10(top) + 1e-9) : 0;
  if (power >= -2 && power <= 3) power = 0;
  const scale = Math.pow(10, power);
  let decimals = 0;
  if (ticks.length > 1) {
    let step = Infinity;
    for (let i = 1; i < ticks.length; i += 1) step = Math.min(step, Math.abs(ticks[i] - ticks[i - 1]));
    decimals = Math.min(8, stepDecimals(step / scale));
  } else if (top > 0) {
    // One tick only: three significant digits at most.
    decimals = Math.min(6, stepDecimals(+(top / scale).toPrecision(3)));
  }
  return { labels: ticks.map((t) => fixed(t / scale, decimals) + unit), factor: power ? `×10^{${power < 0 ? "\u2212" : ""}${Math.abs(power)}}` : "" };
}

// The ticks that get text. If the texts of all ticks do not fit, each second (third, ...) tick gets text.
// positions and sizes are in px along the axis. keep: index of a tick that keeps its text (zero, or 10^0).
export function labelEvery(positions, sizes, gap = 7, keep = 0) {
  const n = positions.length;
  for (let stride = 1; stride < n; stride += 1) {
    const shown = [];
    for (let i = ((keep % stride) + stride) % stride; i < n; i += stride) shown.push(i);
    let fits = true;
    for (let k = 1; k < shown.length; k += 1)
      if (Math.abs(positions[shown[k]] - positions[shown[k - 1]]) < (sizes[shown[k]] + sizes[shown[k - 1]]) / 2 + gap) fits = false;
    if (fits) return positions.map((_, i) => shown.includes(i));
  }
  return positions.map((_, i) => i === Math.max(0, Math.min(n - 1, keep)));
}

// A tick is on the axis if it is in the domain. The small tolerance keeps a tick that is on the frame.
export function inDomain(value, domain, log) {
  const f = (v) => (log ? Math.log10(v) : v);
  const u = (f(value) - f(domain[0])) / (f(domain[1]) - f(domain[0]) || 1);
  return u >= -0.002 && u <= 1.002;
}

// The ticks of one axis with their text and the width of each text in px. keep: the tick at zero (or at 10^0), if the axis has it.
export function axisTicks(domain, log, count, unit = "") {
  const ticks = (log ? ticksLog(domain[0], domain[1]) : ticksLinear(domain[0], domain[1], count)).filter((t) => inDomain(t, domain, log));
  const { labels, factor } = tickLabels(ticks, { log, unit });
  const widths = labels.map((label) => mathWidth(label, TEXT.tick));
  const keep = Math.max(0, ticks.findIndex((t) => (log ? Math.abs(t - 1) < 1e-9 : t === 0)));
  return { ticks, labels, factor, widths, widest: Math.max(0, ...widths), keep };
}

// The font size at which a label fits in the room that it has.
export const fitSize = (text, size, room) => Math.max(9, Math.min(size, (size * room) / (mathWidth(text, size) || 1)));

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

// Colours of the charts. Each gas has one colour in all charts: c1 (blue) for gas 1, c2 (orange) for gas 2.
// ref: reference data (open circles). ink: consensus (dashed) and text. faint: the other admitted workflows.
// wf: the selected workflow in a chart of mixture quantities (composition, selectivity), where no gas colour applies.
// Blue, orange and bluish green stay different for readers with red-green colour blindness.
export const COLORS = { c1: "#1f7fd6", c2: "#c47a00", ref: "#12a46f", ink: "#18212c", faint: "#b8c2ce", rule: "#9aa5b3", grid: "#e9edf2", wf: "#c0264e", cal: "#3f3fa0" };
// Lines of the workflows that a chart compares with the selected workflow. Each line has its own colour and dash
// pattern, so that the lines stay different without colour. The colours are not those of the gases.
export const COMPARE = [
  { color: "#6a3d9a", dash: "9 4" },
  { color: "#56b4e9", dash: "2 4" },
  { color: "#8f8f1f", dash: "10 3 2 3" },
  { color: "#cc79a7", dash: "5 2" },
];
export const STOPS = {
  c1: [[247, 251, 255], [158, 202, 245], [47, 127, 214], [13, 43, 94]],
  c2: [[255, 251, 240], [252, 214, 130], [214, 137, 16], [102, 55, 0]],
  spread: [[250, 246, 250], [233, 178, 200], [199, 68, 110], [92, 15, 58]],
};
