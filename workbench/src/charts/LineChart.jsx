import { useId } from "react";
import { fin } from "../format.js";
import { COLORS, scaler, tickText, ticksLinear, ticksLog, useWidth } from "./scales.js";

// series: [{label, color, x, y, width, dash, opacity, points, r, legend}]
export default function LineChart({ title, series, xlabel, ylabel, xlog, ylog, xdomain, ydomain, height = 270, legendAt = "tl", empty }) {
  const [ref, W] = useWidth();
  const clip = useId().replace(/:/g, "");
  const m = { l: 56, r: 14, t: 8, b: 42 };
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
    const lw = 34 + Math.max(0, ...keys.map((s) => s.label.length)) * 6.3;
    const lh = 8 + keys.length * 16;
    const lx = legendAt.endsWith("r") ? w - lw - 6 : 8;
    const ly = legendAt.startsWith("b") ? h - lh - 6 : 6;
    body = (
      <svg viewBox={`0 0 ${W} ${height}`} width={W} height={height} role="img" aria-label={`${ylabel} against ${xlabel}`}>
        <defs>
          <clipPath id={clip}>
            <rect x={-2} y={-2} width={w + 4} height={h + 4} />
          </clipPath>
        </defs>
        <g transform={`translate(${m.l},${m.t})`} className="axis">
          <rect width={w} height={h} fill="#fff" />
          {yTicks.map((t) => (
            <g key={"y" + t}>
              <line x1={0} x2={w} y1={Y(t)} y2={Y(t)} stroke={COLORS.grid} />
              <text x={-7} y={Y(t) + 3.5} textAnchor="end">{tickText(t)}</text>
            </g>
          ))}
          {xTicks.map((t) => (
            <g key={"x" + t}>
              <line x1={X(t)} x2={X(t)} y1={h} y2={h + 4} stroke={COLORS.rule} />
              <text x={X(t)} y={h + 16} textAnchor="middle">{tickText(t)}</text>
            </g>
          ))}
          <path d={`M0,0V${h}H${w}`} fill="none" stroke={COLORS.rule} />
          <text x={w / 2} y={h + 34} textAnchor="middle" className="axis-label">{xlabel}</text>
          <text transform={`translate(-42,${h / 2}) rotate(-90)`} textAnchor="middle" className="axis-label">{ylabel}</text>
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
          {keys.length && !below ? (
            <g transform={`translate(${lx},${ly})`} className="legend">
              <rect width={lw} height={lh} fill="#fff" fillOpacity={0.92} stroke={COLORS.rule} rx={3} />
              {keys.map((s, i) => (
                <g key={s.label} transform={`translate(0,${12 + i * 16})`}>
                  {s.points ? (
                    <circle cx={15} cy={0} r={4} fill="#fff" stroke={s.color} strokeWidth={2} />
                  ) : (
                    <line x1={6} x2={24} y1={0} y2={0} stroke={s.color} strokeWidth={s.width || 2} strokeDasharray={s.dash} />
                  )}
                  <text x={30} y={3.5}>{s.label}</text>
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
