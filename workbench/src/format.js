export const fin = (v) => v != null && Number.isFinite(v);

export function num(v, digits = 3) {
  if (!fin(v)) return "–";
  if (v === 0) return "0";
  const a = Math.abs(v);
  return a >= 1e4 || a < 1e-3 ? v.toExponential(digits - 1) : String(+v.toPrecision(digits));
}

export function pct(v, digits = 2) {
  if (!fin(v)) return "–";
  const a = Math.abs(v);
  return (a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : v.toFixed(digits)) + "%";
}

export const shortForm = (form) => form.replace(/ \(.*\)$/, "");
