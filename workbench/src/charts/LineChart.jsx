import { useId } from "react";
import { fin } from "../format.js";
import MathText, { Chem, MathSpan } from "./MathText.jsx";
import { mathWidth } from "./mathParse.js";
import { COLORS, TEXT, axisTicks, fitSize, labelEvery, scaler, useWidth } from "./scales.js";

// Minor tick positions: 2 to 9 in each decade of a logarithmic axis, the midpoints of a linear axis.
function minorTicks(domain, major, log) {
  const out = [];
  if (log) {
    for (let e = Math.floor(Math.log10(domain[0])); e <= Math.ceil(Math.log10(domain[1])); e += 1)
      for (let m = 2; m <= 9; m += 1) out.push(m * Math.pow(10, e));
  } else if (major.length > 1) {
    const step = major[1] - major[0];
    for (let v = major[0] - step / 2; v <= domain[1]; v += step) out.push(v);
  }
  return out.filter((v) => v >= domain[0] && v <= domain[1] && !major.some((t) => Math.abs(t - v) < 1e-12 * Math.max(1, Math.abs(v))));
}

// series: [{label, color, x, y, width, dash, opacity, points, r, legend}]
// The axes have a closed frame with ticks on the inside of the four sides, as in a journal figure.
// The text is in Computer Modern, as in LaTeX. MathText writes formulas, variables and powers of ten.
export default function LineChart({ title, series, xlabel, ylabel, xlog, ylog, xdomain, ydomain, height = 300, legendAt = "tl", empty }) {
  const [ref, W] = useWidth();
  const clip = useId().replace(/:/g, "");
  const ok = (x, y) => fin(x) && fin(y) && (!xlog || x > 0) && (!ylog || y > 0);
  const xs = [];
  const ys = [];
  for (const s of series) s.x.forEach((x, i) => ok(x, s.y[i]) && (xs.push(x), ys.push(s.y[i])));

  const keys = series.filter((s) => s.label && s.legend !== false);
  const below = legendAt === "below";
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
    const xAxis = axisTicks(xd, xlog, same ? 5 : 6);
    const yAxis = axisTicks(yd, ylog);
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
    const xMinor = minorTicks(xd, xTicks, xlog).filter((t) => inside(X(t), w));
    const yMinor = minorTicks(yd, yTicks, ylog).filter((t) => inside(Y(t), h));
    const xShown = labelEvery(xTicks.map(X), xAxis.widths, 7, xAxis.keep);
    const yShown = labelEvery(yTicks.map(Y), yTicks.map(() => TEXT.tick), 2, yAxis.keep);
    const xFactor = xAxis.factor ? mathWidth(xAxis.factor, TEXT.tick) : 0;
    const xSize = fitSize(xlabel, TEXT.label, W - 8 - (xFactor ? xFactor + 10 : 0));
    const xWidth = mathWidth(xlabel, xSize);
    // The x label is in the middle of the axis. It moves to the left if the common factor of the axis needs the room.
    const xMiddle = Math.min(w / 2, xFactor ? w - xFactor - 10 - xWidth / 2 : Infinity, W - m.l - 4 - xWidth / 2);
    const lw = 32 + Math.max(0, ...keys.map((s) => mathWidth(s.label, TEXT.legend))) + 9;
    const lh = 9 + keys.length * 17;
    const lx = legendAt.endsWith("r") ? w - lw - 10 : 12;
    const ly = legendAt.startsWith("b") ? h - lh - 10 : 10;
    const tick = (major) => (major ? 6 : 3.5);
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
              if (s.points)
                return s.x.map((x, i) =>
                  ok(x, s.y[i]) ? <circle key={k + "-" + i} cx={X(x)} cy={Y(s.y[i])} r={s.r || 4} fill="#fff" stroke={s.color} strokeWidth={s.r ? 1.3 : 2} /> : null,
                );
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
          {[[xTicks, true], [xMinor, false]].map(([ticks, major]) =>
            ticks.map((t) => (
              <g key={`x${major}${t}`} stroke={COLORS.ink} strokeWidth={1}>
                <line x1={X(t)} x2={X(t)} y1={h} y2={h - tick(major)} />
                <line x1={X(t)} x2={X(t)} y1={0} y2={tick(major)} />
              </g>
            )),
          )}
          {[[yTicks, true], [yMinor, false]].map(([ticks, major]) =>
            ticks.map((t) => (
              <g key={`y${major}${t}`} stroke={COLORS.ink} strokeWidth={1}>
                <line x1={0} x2={tick(major)} y1={Y(t)} y2={Y(t)} />
                <line x1={w} x2={w - tick(major)} y1={Y(t)} y2={Y(t)} />
              </g>
            )),
          )}
          {xTicks.map((t, i) => (xShown[i] ? <MathText key={"xt" + t} className="tick-text" data-axis="x" text={xAxis.labels[i]} size={TEXT.tick} x={X(t)} y={h + 20} textAnchor="middle" /> : null))}
          {yTicks.map((t, i) => (yShown[i] ? <MathText key={"yt" + t} className="tick-text" data-axis="y" text={yAxis.labels[i]} size={TEXT.tick} x={-8} y={Y(t) + 0.322 * TEXT.tick} textAnchor="end" /> : null))}
          {xAxis.factor ? <MathText className="axis-factor" data-axis="x" text={xAxis.factor} size={TEXT.tick} x={w} y={h + 41} textAnchor="end" /> : null}
          {yAxis.factor ? <MathText className="axis-factor" data-axis="y" text={yAxis.factor} size={TEXT.tick} x={0} y={-10} textAnchor="start" /> : null}
          <rect width={w} height={h} fill="none" stroke={COLORS.ink} strokeWidth={1.2} />
          <MathText className="axis-label" data-axis="x" text={xlabel} size={xSize} x={xMiddle} y={h + 41} textAnchor="middle" />
          <MathText className="axis-label" data-axis="y" text={ylabel} size={fitSize(ylabel, TEXT.label, h + 2 * m.t - 4)} transform={`translate(${16 - m.l},${h / 2}) rotate(-90)`} textAnchor="middle" />
          {keys.length && !below ? (
            <g transform={`translate(${lx},${ly})`} className="legend">
              <rect width={lw} height={lh} fill="#fff" fillOpacity={0.94} stroke={COLORS.ink} strokeWidth={0.9} />
              {keys.map((s, i) => (
                <g key={s.label} transform={`translate(0,${13 + i * 17})`}>
                  {s.points ? (
                    <circle cx={16} cy={0} r={4} fill="#fff" stroke={s.color} strokeWidth={2} />
                  ) : (
                    <line x1={6} x2={26} y1={0} y2={0} stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} />
                  )}
                  <MathText text={s.label} size={TEXT.legend} x={32} y={4.2} />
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
              <svg width="26" height="10" aria-hidden="true">
                {s.points ? <circle cx="13" cy="5" r="3.2" fill="#fff" stroke={s.color} strokeWidth="1.6" /> : <line x1="2" x2="24" y1="5" y2="5" stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} />}
              </svg>
              <MathSpan text={s.label} />
            </span>
          ))}
        </div>
      ) : null}
    </figure>
  );
}
