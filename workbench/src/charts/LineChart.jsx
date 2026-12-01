import { useId } from "react";
import { fin } from "../shared/format.js";
import MathText, { Chem, MathSpan } from "./MathText.jsx";
import { mathWidth } from "./mathParse.js";
import { COLORS, TEXT, axisTicks, fitSize, labelEvery, minorTicks, scaler, tickCount, useWidth } from "./scales.js";

// Size of the legend box in px: the sample (line or circle) at the left, the text at the right.
const KEY = { row: 17, sample: 32, pad: 9 };
// The legend box stays this far from the frame and from the data.
const LEGEND_GAP = 10;
const CLEAR = 3;

// The fill of a band series (band: true, with lo and hi in place of y): the range between two curves.
const BAND_OPACITY = 0.18;

// A band series as two line series (its edges) and the middle, for the domain and for the legend placement.
const edges = (s) => [{ ...s, y: s.lo }, { ...s, y: s.hi }, { ...s, y: s.lo.map((v, i) => (fin(v) && fin(s.hi[i]) ? 0.5 * (v + s.hi[i]) : NaN)) }];
const asLines = (series) => series.flatMap((s) => (s.band ? edges(s).map((e) => ({ ...e, band: false })) : [s]));

// The open circle of a point series, or of the markers of a line (marker: true).
const ring = (s) => ({ r: s.r || 4, strokeWidth: s.r ? 1.3 : 2 });

// The symbol of a series in a legend: a short line, an open circle, or a line with a circle, as in the plot.
function Sample({ s, x = 16, y = 0 }) {
  const circle = <circle cx={x} cy={y} r={s.r ? s.r + 0.7 : 4} fill="#fff" stroke={s.color} strokeWidth={s.r ? 1.4 : 2} />;
  if (s.points) return circle;
  if (s.band) return <rect x={x - 10} y={y - 5} width={20} height={10} fill={s.color} opacity={s.opacity || BAND_OPACITY} />;
  return (
    <>
      <line x1={x - 10} x2={x + 10} y1={y} y2={y} stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} opacity={s.opacity || 1} />
      {s.marker ? circle : null}
    </>
  );
}

// Points along the drawn data in px, with the half width of the mark. The legend box must not cover them.
function dataPoints(series, ok, X, Y, w, h) {
  const out = [];
  const keep = (px, py, rad) => {
    if (px >= -rad && px <= w + rad && py >= -rad && py <= h + rad) out.push([px, py, rad]);
  };
  for (const s of series) {
    if (s.points || s.marker) s.x.forEach((x, i) => ok(x, s.y[i]) && keep(X(x), Y(s.y[i]), (s.r || 4) + 1.5));
    if (s.points) continue;
    const rad = (s.width || 2) / 2 + 0.5;
    let last = null;
    s.x.forEach((x, i) => {
      if (!ok(x, s.y[i])) {
        last = null;
        return;
      }
      const p = [X(x), Y(s.y[i])];
      if (last) {
        const n = Math.max(1, Math.min(400, Math.ceil(Math.hypot(p[0] - last[0], p[1] - last[1]) / 3)));
        for (let k = 1; k <= n; k += 1) keep(last[0] + ((p[0] - last[0]) * k) / n, last[1] + ((p[1] - last[1]) * k) / n, rad);
      } else keep(p[0], p[1], rad);
      last = p;
    });
  }
  return out;
}

// The corner of the legend box: the corner of legendAt if the box covers no data there, else the first other
// corner where it covers no data. If the box covers data in each corner, or does not fit, the legend goes below the plot.
function legendCorner(prefer, size, plot, points) {
  const [lw, lh] = size;
  const [w, h] = plot;
  if (lw > w - 2 * LEGEND_GAP || lh > h - 2 * LEGEND_GAP) return null;
  const at = { tl: [LEGEND_GAP + 2, LEGEND_GAP], tr: [w - lw - LEGEND_GAP, LEGEND_GAP], bl: [LEGEND_GAP + 2, h - lh - LEGEND_GAP], br: [w - lw - LEGEND_GAP, h - lh - LEGEND_GAP] };
  const flip = (c, k) => (k === 0 ? c : k === 1 ? c[0] + (c[1] === "l" ? "r" : "l") : k === 2 ? (c[0] === "t" ? "b" : "t") + c[1] : (c[0] === "t" ? "b" : "t") + (c[1] === "l" ? "r" : "l"));
  const first = at[prefer] ? prefer : "tl";
  for (let k = 0; k < 4; k += 1) {
    const [x0, y0] = at[flip(first, k)];
    const covered = points.some(([px, py, rad]) => px + rad > x0 - CLEAR && px - rad < x0 + lw + CLEAR && py + rad > y0 - CLEAR && py - rad < y0 + lh + CLEAR);
    if (!covered) return [x0, y0];
  }
  return null;
}

// series: [{label, color, x, y, width, dash, opacity, points, r, marker, legend, legendOrder}]
// points: open circles and no line. marker (optional): a line with an open circle at each point.
// legendOrder (optional): the place of the series in the legend, smaller first. The default keeps the order of series.
// The axes have a closed frame with ticks on the inside of the four sides, as in a journal figure.
// The text is in Computer Modern, as in LaTeX. MathText writes formulas, variables and powers of ten.
// legendAt: the preferred corner of the legend box (tl, tr, bl, br), or "below". The box moves to another corner,
// or below the plot, if it would cover data.
export default function LineChart({ title, series, xlabel, ylabel, xlog, ylog, xdomain, ydomain, height = 300, legendAt = "tl", empty }) {
  const [ref, W] = useWidth();
  const clip = useId().replace(/:/g, "");
  const ok = (x, y) => fin(x) && fin(y) && (!xlog || x > 0) && (!ylog || y > 0);
  const xs = [];
  const ys = [];
  const lines = asLines(series);
  for (const s of lines) s.x.forEach((x, i) => ok(x, s.y[i]) && (xs.push(x), ys.push(s.y[i])));

  const keys = series
    .map((s, i) => [s, i])
    .filter(([s]) => s.label && s.legend !== false)
    .sort((a, b) => (a[0].legendOrder ?? 0) - (b[0].legendOrder ?? 0) || a[1] - b[1])
    .map(([s]) => s);
  let below = legendAt === "below";
  let left = 60;
  let body = <p className="chart-empty">{empty || "No values"}</p>;
  if (xs.length) {
    let xd = xdomain || [Math.min(...xs), Math.max(...xs)];
    let yd = ydomain || [ylog ? Math.min(...ys) : Math.min(0, ...ys), Math.max(...ys)];
    if (xd[0] === xd[1]) xd = xlog ? [xd[0] / 2, xd[1] * 2] : [xd[0] - 1, xd[1] + 1];
    if (ylog) yd = [yd[0] / 1.3, yd[1] * 1.3];
    else if (!ydomain) yd = [yd[0], yd[1] + (yd[1] - yd[0] || 1) * 0.07];
    // If the two axes have the same domain (predicted against reference), they get the same ticks.
    const same = !xlog === !ylog && xd[0] === yd[0] && xd[1] === yd[1];
    // The number of ticks follows the length of the axis: more ticks on a wide screen, less on a phone.
    const yCount = tickCount(height - 60, 48);
    const xAxis = axisTicks(xd, xlog, same ? yCount : tickCount(W - 80));
    const yAxis = axisTicks(yd, ylog, yCount);
    // The room at the left fits the longest tick text and the axis label. The room at the right fits one half of the last tick text.
    const m = { l: Math.max(60, Math.ceil(yAxis.widest + 33)), r: Math.max(16, Math.ceil(xAxis.widest / 2) + 3), t: yAxis.factor ? 28 : 10, b: 50 };
    left = m.l;
    const w = W - m.l - m.r;
    const h = height - m.t - m.b;
    const X = scaler(xd, [0, w], xlog);
    const Y = scaler(yd, [h, 0], ylog);
    const inside = (v, size) => v >= -0.5 && v <= size + 0.5;
    const xTicks = xAxis.ticks;
    const yTicks = yAxis.ticks;
    // Minor ticks closer than 4 px make a grey band. Then the axis has no minor ticks.
    const minor = (domain, major, log, scale, size) => {
      const out = minorTicks(domain, major, log).map(scale).filter((p) => inside(p, size)).sort((a, b) => a - b);
      for (let i = 1; i < out.length; i += 1) if (Math.abs(out[i] - out[i - 1]) < 4) return [];
      return out;
    };
    const xMinor = minor(xd, xTicks, xlog, X, w);
    const yMinor = minor(yd, yTicks, ylog, Y, h);
    const xShown = labelEvery(xTicks.map(X), xAxis.widths, 7, xAxis.keep);
    const yShown = labelEvery(yTicks.map(Y), yTicks.map(() => TEXT.tick), 2, yAxis.keep);
    const xFactor = xAxis.factor ? mathWidth(xAxis.factor, TEXT.tick) : 0;
    const xSize = fitSize(xlabel, TEXT.label, W - 8 - (xFactor ? xFactor + 10 : 0));
    const xWidth = mathWidth(xlabel, xSize);
    // The x label is in the middle of the axis. It moves to the left if the common factor of the axis needs the room.
    const xMiddle = Math.min(w / 2, xFactor ? w - xFactor - 10 - xWidth / 2 : Infinity, W - m.l - 4 - xWidth / 2);
    const lw = KEY.sample + Math.max(0, ...keys.map((s) => mathWidth(s.label, TEXT.legend))) + KEY.pad;
    const lh = KEY.pad + keys.length * KEY.row;
    const corner = keys.length && !below ? legendCorner(legendAt, [lw, lh], [w, h], dataPoints(lines, ok, X, Y, w, h)) : null;
    // The closed outline of a band: along hi, then back along lo, one polygon for each run of valid points.
    const bandPath = (s) => {
      let d = "";
      let run = [];
      const close = () => {
        if (run.length > 1) d += "M" + [...run.map((i) => [X(s.x[i]), Y(s.hi[i])]), ...run.reverse().map((i) => [X(s.x[i]), Y(s.lo[i])])].map((p) => p[0].toFixed(1) + "," + p[1].toFixed(1)).join("L") + "Z";
        run = [];
      };
      s.x.forEach((x, i) => (ok(x, s.lo[i]) && ok(x, s.hi[i]) ? run.push(i) : close()));
      close();
      return d;
    };
    if (keys.length && !corner) below = true;
    const tick = (major) => (major ? 6 : 3.5);
    const tickMarks = (positions, major, axis) =>
      positions.map((p, i) => (
        <g key={`${axis}${major ? "M" : "m"}${i}`} stroke={COLORS.ink} strokeWidth={major ? 1 : 0.8}>
          {axis === "x" ? (
            <>
              <line x1={p} x2={p} y1={h} y2={h - tick(major)} />
              <line x1={p} x2={p} y1={0} y2={tick(major)} />
            </>
          ) : (
            <>
              <line x1={0} x2={tick(major)} y1={p} y2={p} />
              <line x1={w} x2={w - tick(major)} y1={p} y2={p} />
            </>
          )}
        </g>
      ));
    body = (
      <svg viewBox={`0 0 ${W} ${height}`} width={W} height={height} role="img" aria-label={`${ylabel} against ${xlabel}`}>
        <defs>
          <clipPath id={clip}>
            <rect x={-2} y={-2} width={w + 4} height={h + 4} />
          </clipPath>
        </defs>
        <g transform={`translate(${m.l},${m.t})`} className="axis">
          <rect width={w} height={h} fill="#fff" />
          <g clipPath={`url(#${clip})`}>
            {series.map((s, k) => {
              if (!s.band) return null;
              const d = bandPath(s);
              return d ? <path key={"band" + k} d={d} fill={s.color} opacity={s.opacity || BAND_OPACITY} stroke="none" /> : null;
            })}
            {series.map((s, k) => {
              if (s.points || s.band) return null;
              let d = "";
              let pen = false;
              s.x.forEach((x, i) => {
                if (!ok(x, s.y[i])) {
                  pen = false;
                  return;
                }
                d += (pen ? "L" : "M") + X(x).toFixed(1) + "," + Y(s.y[i]).toFixed(1);
                pen = true;
              });
              return d ? (
                <path key={k} d={d} fill="none" stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} opacity={s.opacity || 1} strokeLinejoin="round" strokeLinecap="round" />
              ) : null;
            })}
          </g>
          {/* The circles are not clipped: a point on the frame stays a full circle. A point outside the axes is not drawn. */}
          {series.map((s, k) =>
            s.points || s.marker
              ? s.x.map((x, i) => {
                  if (!ok(x, s.y[i])) return null;
                  const px = X(x);
                  const py = Y(s.y[i]);
                  return inside(px, w) && inside(py, h) ? <circle key={k + "-" + i} cx={px} cy={py} {...ring(s)} fill="#fff" stroke={s.color} /> : null;
                })
              : null,
          )}
          {tickMarks(xMinor, false, "x")}
          {tickMarks(xTicks.map(X), true, "x")}
          {tickMarks(yMinor, false, "y")}
          {tickMarks(yTicks.map(Y), true, "y")}
          {xTicks.map((t, i) => (xShown[i] ? <MathText key={"xt" + t} className="tick-text" data-axis="x" text={xAxis.labels[i]} size={TEXT.tick} x={X(t)} y={h + 20} textAnchor="middle" /> : null))}
          {yTicks.map((t, i) => (yShown[i] ? <MathText key={"yt" + t} className="tick-text" data-axis="y" text={yAxis.labels[i]} size={TEXT.tick} x={-8} y={Y(t) + 0.322 * TEXT.tick} textAnchor="end" /> : null))}
          {xAxis.factor ? <MathText className="axis-factor" data-axis="x" text={xAxis.factor} size={TEXT.tick} x={w} y={h + 41} textAnchor="end" /> : null}
          {yAxis.factor ? <MathText className="axis-factor" data-axis="y" text={yAxis.factor} size={TEXT.tick} x={0} y={-10} textAnchor="start" /> : null}
          <rect width={w} height={h} fill="none" stroke={COLORS.ink} strokeWidth={1.2} />
          <MathText className="axis-label" data-axis="x" text={xlabel} size={xSize} x={xMiddle} y={h + 41} textAnchor="middle" />
          <MathText className="axis-label" data-axis="y" text={ylabel} size={fitSize(ylabel, TEXT.label, h + 2 * m.t - 4)} transform={`translate(${16 - m.l},${h / 2}) rotate(-90)`} textAnchor="middle" />
          {corner ? (
            <g transform={`translate(${corner[0]},${corner[1]})`} className="legend">
              <rect width={lw} height={lh} fill="#fff" stroke={COLORS.ink} strokeWidth={0.9} />
              {keys.map((s, i) => (
                <g key={s.label} transform={`translate(0,${13 + i * KEY.row})`}>
                  <Sample s={s} />
                  <MathText text={s.label} size={TEXT.legend} x={KEY.sample} y={4.2} />
                </g>
              ))}
            </g>
          ) : null}
        </g>
      </svg>
    );
  }
  return (
    <figure className="chart-block">
      {title ? <figcaption>{typeof title === "string" ? <Chem text={title} /> : title}</figcaption> : null}
      <div ref={ref}>{body}</div>
      {below && keys.length && xs.length ? (
        <div className="chart-legend" style={{ marginLeft: left }}>
          {keys.map((s) => (
            <span key={s.label}>
              <svg width="26" height="12" aria-hidden="true">
                <Sample s={s} x={13} y={6} />
              </svg>
              <MathSpan text={s.label} />
            </span>
          ))}
        </div>
      ) : null}
    </figure>
  );
}
