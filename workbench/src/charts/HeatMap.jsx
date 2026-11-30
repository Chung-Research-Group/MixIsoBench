import { useId } from "react";
import { fin } from "../format.js";
import { COLORS, colorAt, scaler, tickText, ticksLinear, ticksLog, useWidth } from "./scales.js";

function edges(values, log) {
  const u = log ? values.map(Math.log10) : values.slice();
  const e = [u[0] - (u[1] - u[0]) / 2];
  for (let i = 1; i < u.length; i++) e.push((u[i - 1] + u[i]) / 2);
  e.push(u[u.length - 1] + (u[u.length - 1] - u[u.length - 2]) / 2);
  return log ? e.map((t) => Math.pow(10, t)) : e;
}

// z[i][j] over x[i] (horizontal) and y[j] (vertical). blank(i, j): no value. hatch(i, j): flagged state.
export default function HeatMap({ title, x, y, z, xlog, xlabel, ylabel, stops, zmax, unit = "", blank, hatch, pick, onPick, onHover, marks = [], height = 330 }) {
  const [ref, W] = useWidth();
  const id = useId().replace(/:/g, "");
  const m = { l: 66, r: 72, t: 10, b: 50 };
  const w = W - m.l - m.r;
  const h = height - m.t - m.b;
  const ex = edges(x, xlog);
  const ey = edges(y, false);
  const X = scaler([ex[0], ex[ex.length - 1]], [0, w], xlog);
  const Y = scaler([ey[0], ey[ey.length - 1]], [h, 0], false);
  let top = zmax;
  if (!fin(top)) {
    top = 0;
    for (const row of z) for (const v of row) if (fin(v) && v > top) top = v;
  }
  if (!(top > 0)) top = 1;
  const cell = (event) => {
    const box = event.currentTarget.getBoundingClientRect();
    const px = ((event.clientX - box.left) / box.width) * w;
    const py = ((event.clientY - box.top) / box.height) * h;
    let i = 0;
    let j = 0;
    for (let k = 0; k < x.length; k++) if (px >= X(ex[k]) && px <= X(ex[k + 1])) i = k;
    for (let k = 0; k < y.length; k++) if (py <= Y(ey[k]) && py >= Y(ey[k + 1])) j = k;
    return [i, j];
  };
  const inside = (v, size) => v >= -0.5 && v <= size + 0.5;
  const xTicks = (xlog ? ticksLog(ex[0], ex[ex.length - 1]) : ticksLinear(ex[0], ex[ex.length - 1], 6)).filter((t) => inside(X(t), w));
  const yTicks = ticksLinear(ey[0], ey[ey.length - 1], 5).filter((t) => inside(Y(t), h));
  const cells = [];
  for (let i = 0; i < x.length; i++)
    for (let j = 0; j < y.length; j++) {
      const v = z[i][j];
      const none = !fin(v) || (blank && blank(i, j));
      const x0 = X(ex[i]);
      const y0 = Y(ey[j + 1]);
      const cw = X(ex[i + 1]) - x0;
      const ch = Y(ey[j]) - y0;
      cells.push(<rect key={`${i}-${j}`} x={x0} y={y0} width={cw + 0.5} height={ch + 0.5} fill={none ? "#d9dee5" : colorAt(stops, v / top)} />);
      if (hatch && hatch(i, j)) cells.push(<rect key={`h${i}-${j}`} x={x0} y={y0} width={cw} height={ch} fill={`url(#${id}h)`} opacity={0.55} />);
    }
  return (
    <figure className="chart-block">
      {title ? <figcaption>{title}</figcaption> : null}
      <div ref={ref}>
      <svg viewBox={`0 0 ${W} ${height}`} width={W} height={height} role="img" aria-label={title || "Map"}>
        <defs>
          <pattern id={id + "h"} width={6} height={6} patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
            <line x1={0} y1={0} x2={0} y2={6} stroke={COLORS.ink} strokeWidth={1.6} />
          </pattern>
          <linearGradient id={id + "g"} x1={0} y1={1} x2={0} y2={0}>
            {stops.map((c, i) => (
              <stop key={i} offset={i / (stops.length - 1)} stopColor={`rgb(${c.join(",")})`} />
            ))}
          </linearGradient>
        </defs>
        <g transform={`translate(${m.l},${m.t})`} className="axis">
          {cells}
          {marks.map((mk, i) => (
            <circle key={i} cx={X(mk.x)} cy={Y(mk.y)} r={5} fill="#fff" stroke={COLORS.ref} strokeWidth={2.5} />
          ))}
          {pick ? (
            <rect x={X(ex[pick[0]])} y={Y(ey[pick[1] + 1])} width={X(ex[pick[0] + 1]) - X(ex[pick[0]])} height={Y(ey[pick[1]]) - Y(ey[pick[1] + 1])} fill="none" stroke={COLORS.ink} strokeWidth={2} />
          ) : null}
          {xTicks.map((t) => (
            <g key={"x" + t}>
              <line x1={X(t)} x2={X(t)} y1={h} y2={h + 5} stroke={COLORS.ink} />
              <text x={X(t)} y={h + 18} textAnchor="middle">{tickText(t)}</text>
            </g>
          ))}
          {yTicks.map((t) => (
            <g key={"y" + t}>
              <line x1={-5} x2={0} y1={Y(t)} y2={Y(t)} stroke={COLORS.ink} />
              <text x={-8} y={Y(t) + 4.2} textAnchor="end">{tickText(t)}</text>
            </g>
          ))}
          <rect width={w} height={h} fill="none" stroke={COLORS.ink} strokeWidth={1.2} />
          <text x={w / 2} y={h + 40} textAnchor="middle" className="axis-label">{xlabel}</text>
          <text transform={`translate(-50,${h / 2}) rotate(-90)`} textAnchor="middle" className="axis-label">{ylabel}</text>
          <g transform={`translate(${w + 14},0)`}>
            <rect width={12} height={h} fill={`url(#${id}g)`} stroke={COLORS.ink} />
            {ticksLinear(0, top, 4).map((t) => (
              <g key={t} transform={`translate(0,${h - (t / top) * h})`}>
                <line x1={12} x2={17} stroke={COLORS.ink} />
                <text x={20} y={4.2}>{tickText(t) + unit}</text>
              </g>
            ))}
          </g>
          <rect
            className="map-hit"
            width={w}
            height={h}
            fill="transparent"
            style={{ cursor: onPick ? "crosshair" : "default" }}
            onMouseMove={onHover ? (e) => onHover(cell(e)) : undefined}
            onMouseLeave={onHover ? () => onHover(null) : undefined}
            onClick={onPick ? (e) => onPick(cell(e)) : undefined}
          />
        </g>
      </svg>
      </div>
    </figure>
  );
}
