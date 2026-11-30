import { useId } from "react";
import { fin } from "../format.js";
import MathText, { Chem } from "./MathText.jsx";
import { mathWidth } from "./mathParse.js";
import { COLORS, TEXT, axisTicks, colorAt, fitSize, labelEvery, scaler, useWidth } from "./scales.js";

function edges(values, log) {
  const u = log ? values.map(Math.log10) : values.slice();
  const e = [u[0] - (u[1] - u[0]) / 2];
  for (let i = 1; i < u.length; i++) e.push((u[i - 1] + u[i]) / 2);
  e.push(u[u.length - 1] + (u[u.length - 1] - u[u.length - 2]) / 2);
  return log ? e.map((t) => Math.pow(10, t)) : e;
}

// z[i][j] over x[i] (horizontal) and y[j] (vertical). blank(i, j): no value. hatch(i, j): flagged state.
// The text is in Computer Modern, as in LaTeX. The ticks of each axis and of the colour bar have the same number of decimals.
export default function HeatMap({ title, x, y, z, xlog, xlabel, ylabel, stops, zmax, unit = "", blank, hatch, pick, onPick, onHover, marks = [], height = 330 }) {
  const [ref, W] = useWidth();
  const id = useId().replace(/:/g, "");
  const ex = edges(x, xlog);
  const ey = edges(y, false);
  let top = zmax;
  if (!fin(top)) {
    top = 0;
    for (const row of z) for (const v of row) if (fin(v) && v > top) top = v;
  }
  if (!(top > 0)) top = 1;
  const xAxis = axisTicks([ex[0], ex[ex.length - 1]], xlog, 6);
  const yAxis = axisTicks([ey[0], ey[ey.length - 1]], false, 5);
  const zAxis = axisTicks([0, top], false, 4, unit);
  // The room at the left fits the longest tick text and the axis label. The room at the right fits the colour bar and its tick text.
  const m = { l: Math.max(60, Math.ceil(yAxis.widest + 33)), r: Math.max(72, Math.ceil(zAxis.widest + 40)), t: yAxis.factor || zAxis.factor ? 28 : 10, b: 50 };
  const w = W - m.l - m.r;
  const h = height - m.t - m.b;
  const X = scaler([ex[0], ex[ex.length - 1]], [0, w], xlog);
  const Y = scaler([ey[0], ey[ey.length - 1]], [h, 0], false);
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
  const xTicks = xAxis.ticks;
  const yTicks = yAxis.ticks;
  const xShown = labelEvery(xTicks.map(X), xAxis.widths, 7, xAxis.keep);
  const yShown = labelEvery(yTicks.map(Y), yTicks.map(() => TEXT.tick), 2, yAxis.keep);
  const zShown = labelEvery(zAxis.ticks.map((t) => (t / top) * h), zAxis.ticks.map(() => TEXT.tick), 2, zAxis.keep);
  const xFactor = xAxis.factor ? mathWidth(xAxis.factor, TEXT.tick) : 0;
  const xSize = fitSize(xlabel, TEXT.label, W - 8 - (xFactor ? xFactor + 10 : 0));
  const xWidth = mathWidth(xlabel, xSize);
  // The x label is in the middle of the axis. It moves to the left if the common factor of the axis needs the room.
  const xMiddle = Math.min(w / 2, xFactor ? w - xFactor - 10 - xWidth / 2 : Infinity, W - m.l - 4 - xWidth / 2);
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
      {title ? <figcaption>{typeof title === "string" ? <Chem text={title} /> : title}</figcaption> : null}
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
          {xTicks.map((t, i) => (
            <g key={"x" + t}>
              <line x1={X(t)} x2={X(t)} y1={h} y2={h + 5} stroke={COLORS.ink} />
              {xShown[i] ? <MathText className="tick-text" data-axis="x" text={xAxis.labels[i]} size={TEXT.tick} x={X(t)} y={h + 20} textAnchor="middle" /> : null}
            </g>
          ))}
          {yTicks.map((t, i) => (
            <g key={"y" + t}>
              <line x1={-5} x2={0} y1={Y(t)} y2={Y(t)} stroke={COLORS.ink} />
              {yShown[i] ? <MathText className="tick-text" data-axis="y" text={yAxis.labels[i]} size={TEXT.tick} x={-8} y={Y(t) + 0.322 * TEXT.tick} textAnchor="end" /> : null}
            </g>
          ))}
          {xAxis.factor ? <MathText className="axis-factor" data-axis="x" text={xAxis.factor} size={TEXT.tick} x={w} y={h + 41} textAnchor="end" /> : null}
          {yAxis.factor ? <MathText className="axis-factor" data-axis="y" text={yAxis.factor} size={TEXT.tick} x={0} y={-10} textAnchor="start" /> : null}
          <rect width={w} height={h} fill="none" stroke={COLORS.ink} strokeWidth={1.2} />
          <MathText className="axis-label" data-axis="x" text={xlabel} size={xSize} x={xMiddle} y={h + 41} textAnchor="middle" />
          <MathText className="axis-label" data-axis="y" text={ylabel} size={fitSize(ylabel, TEXT.label, h + 2 * m.t - 4)} transform={`translate(${16 - m.l},${h / 2}) rotate(-90)`} textAnchor="middle" />
          <g transform={`translate(${w + 14},0)`} className="colour-bar">
            <rect width={12} height={h} fill={`url(#${id}g)`} stroke={COLORS.ink} />
            {zAxis.ticks.map((t, i) => (
              <g key={t} transform={`translate(0,${h - (t / top) * h})`}>
                <line x1={12} x2={17} stroke={COLORS.ink} />
                {zShown[i] ? <MathText className="tick-text" data-axis="z" text={zAxis.labels[i]} size={TEXT.tick} x={20} y={0.322 * TEXT.tick} /> : null}
              </g>
            ))}
            {zAxis.factor ? <MathText className="axis-factor" data-axis="z" text={zAxis.factor} size={TEXT.tick} x={0} y={-10} textAnchor="start" /> : null}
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
