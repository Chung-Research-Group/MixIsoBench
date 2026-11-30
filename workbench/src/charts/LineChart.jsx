import { useId } from "react";
import { fin } from "../format.js";
import { COLORS, scaler, tickText, ticksLinear, ticksLog, useWidth } from "./scales.js";

// Tick text. A power of ten outside 0.001 to 1000 on a logarithmic axis is written as 10 with an exponent.
function TickText({ value, log, ...place }) {
  const exponent = Math.round(Math.log10(value));
  if (log && value > 0 && Math.abs(value / Math.pow(10, exponent) - 1) < 1e-9 && Math.abs(exponent) > 3)
    return (
      <text {...place}>
        10<tspan dy={-5} fontSize={9.5}>{String(exponent).replace("-", "−")}</tspan>
      </text>
    );
  return <text {...place}>{tickText(value).replace("-", "−")}</text>;
}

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
export default function LineChart({ title, series, xlabel, ylabel, xlog, ylog, xdomain, ydomain, height = 300, legendAt = "tl", empty }) {
  const [ref, W] = useWidth();
  const clip = useId().replace(/:/g, "");
  const m = { l: 66, r: 16, t: 10, b: 50 };
  const w = W - m.l - m.r;
  const h = height - m.t - m.b;
  const ok = (x, y) => fin(x) && fin(y) && (!xlog || x > 0) && (!ylog || y > 0);
  const xs = [];
  const ys = [];
  for (const s of series) s.x.forEach((x, i) => ok(x, s.y[i]) && (xs.push(x), ys.push(s.y[i])));

  const keys = series.filter((s) => s.label && s.legend !== false);
  const below = legendAt === "below";
  let body = <p className="chart-empty">{empty || "No values"}</p>;
  if (xs.length) {
    let xd = xdomain || [Math.min(...xs), Math.max(...xs)];
    let yd = ydomain || [ylog ? Math.min(...ys) : Math.min(0, ...ys), Math.max(...ys)];
    if (xd[0] === xd[1]) xd = xlog ? [xd[0] / 2, xd[1] * 2] : [xd[0] - 1, xd[1] + 1];
    if (ylog) yd = [yd[0] / 1.3, yd[1] * 1.3];
    else if (!ydomain) yd = [yd[0], yd[1] + (yd[1] - yd[0] || 1) * 0.07];
    const X = scaler(xd, [0, w], xlog);
    const Y = scaler(yd, [h, 0], ylog);
    const inside = (v, size) => v >= -0.5 && v <= size + 0.5;
    const yTicks = (ylog ? ticksLog(yd[0], yd[1]) : ticksLinear(yd[0], yd[1])).filter((t) => inside(Y(t), h));
    const xTicks = (xlog ? ticksLog(xd[0], xd[1]) : ticksLinear(xd[0], xd[1], 6)).filter((t) => inside(X(t), w));
    const xMinor = minorTicks(xd, xTicks, xlog).filter((t) => inside(X(t), w));
    const yMinor = minorTicks(yd, yTicks, ylog).filter((t) => inside(Y(t), h));
    const lw = 36 + Math.max(0, ...keys.map((s) => s.label.length)) * 6.8;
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
          {xTicks.map((t) => (
            <TickText key={"xt" + t} value={t} log={xlog} x={X(t)} y={h + 18} textAnchor="middle" />
          ))}
          {yTicks.map((t) => (
            <TickText key={"yt" + t} value={t} log={ylog} x={-8} y={Y(t) + 4.2} textAnchor="end" />
          ))}
          <rect width={w} height={h} fill="none" stroke={COLORS.ink} strokeWidth={1.2} />
          <text x={w / 2} y={h + 40} textAnchor="middle" className="axis-label">{xlabel}</text>
          <text transform={`translate(-50,${h / 2}) rotate(-90)`} textAnchor="middle" className="axis-label">{ylabel}</text>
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
                  <text x={32} y={4}>{s.label}</text>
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
      {title ? <figcaption>{title}</figcaption> : null}
      <div ref={ref}>{body}</div>
      {below && keys.length && xs.length ? (
        <div className="chart-legend">
          {keys.map((s) => (
            <span key={s.label}>
              <svg width="26" height="10" aria-hidden="true">
                {s.points ? <circle cx="13" cy="5" r="3.2" fill="#fff" stroke={s.color} strokeWidth="1.6" /> : <line x1="2" x2="24" y1="5" y2="5" stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} />}
              </svg>
              {s.label}
            </span>
          ))}
        </div>
      ) : null}
    </figure>
  );
}
