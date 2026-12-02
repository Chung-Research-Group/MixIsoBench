import { useId } from "react";
import { fin } from "../shared/format.js";
import MathText, { Chem, MathSpan } from "./MathText.jsx";
import { mathWidth } from "./mathParse.js";
import { COLORS, TEXT, axisTicks, colorAt, fitSize, labelEvery, minorTicks, scaler, tickCount, useWidth } from "./scales.js";

// Colour of a cell without a value.
const BLANK = "#d9dee5";
// Size of the colour bar in px.
const BAR = { gap: 14, width: 12, tick: 5 };

function edges(values, log) {
  const u = log ? values.map(Math.log10) : values.slice();
  const e = [u[0] - (u[1] - u[0]) / 2];
  for (let i = 1; i < u.length; i++) e.push((u[i - 1] + u[i]) / 2);
  e.push(u[u.length - 1] + (u[u.length - 1] - u[u.length - 2]) / 2);
  return log ? e.map((t) => Math.pow(10, t)) : e;
}

// The symbol of one entry of a map key, 18 px square.
function KeySymbol({ kind, id }) {
  if (kind === "ring") return <circle cx={9} cy={9} r={5} fill="#fff" stroke={COLORS.ref} strokeWidth={2.5} />;
  if (kind === "pick")
    return (
      <>
        <rect x={2.5} y={2.5} width={13} height={13} fill="none" stroke="#fff" strokeWidth={3.5} />
        <rect x={2.5} y={2.5} width={13} height={13} fill="none" stroke={COLORS.ink} strokeWidth={1.8} />
      </>
    );
  if (kind === "hatch")
    return (
      <>
        <defs>
          <pattern id={id} width={6} height={6} patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
            <line x1={0} y1={0} x2={0} y2={6} stroke={COLORS.ink} strokeWidth={1.6} />
          </pattern>
        </defs>
        <rect x={1.5} y={1.5} width={15} height={15} fill="#fff" stroke={COLORS.rule} strokeWidth={1} />
        <rect x={1.5} y={1.5} width={15} height={15} fill={`url(#${id})`} opacity={0.55} />
      </>
    );
  return <rect x={1.5} y={1.5} width={15} height={15} fill={BLANK} stroke={COLORS.rule} strokeWidth={1} />;
}

// The key of the marks of a map, in a box: rings, the selected cell, grey and hatched cells.
// keys: [{kind: "ring" | "pick" | "blank" | "hatch", label}].
export function MapKey({ keys, className = "" }) {
  const id = useId().replace(/:/g, "");
  if (!keys || !keys.length) return null;
  return (
    <div className={"chart-legend map-key " + className}>
      {keys.map((k, i) => (
        <span key={k.kind + i}>
          <svg width="18" height="18" viewBox="0 0 18 18" aria-hidden="true">
            <KeySymbol kind={k.kind} id={`${id}h${i}`} />
          </svg>
          {typeof k.label === "string" ? <MathSpan text={k.label} /> : k.label}
        </span>
      ))}
    </div>
  );
}

// z[i][j] over x[i] (horizontal) and y[j] (vertical). blank(i, j): no value. hatch(i, j): flagged grid point.
// The text is in Computer Modern, as in LaTeX. The ticks of each axis and of the colour bar have the same number of decimals.
// zlabel (optional): the unit of the colour scale, above the colour bar, for example "mol/kg".
// keys (optional): the key of the marks, below the map (see MapKey).
export default function HeatMap({ title, x, y, z, xlog, xlabel, ylabel, stops, zmax, unit = "", zlabel = "", blank, hatch, pick, onPick, onHover, marks = [], keys, height = 330 }) {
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
  const xd = [ex[0], ex[ex.length - 1]];
  const yd = [ey[0], ey[ey.length - 1]];
  const xAxis = axisTicks(xd, xlog, tickCount(W - 150));
  const yAxis = axisTicks(yd, false, tickCount(height - 60, 50));
  const zAxis = axisTicks([0, top], false, 4, unit);
  // The text above the colour bar: the common factor of the ticks and the unit.
  const zHead = [zAxis.factor, zlabel].filter(Boolean).join(" ");
  const zHeadWidth = zHead ? mathWidth(zHead, TEXT.tick) : 0;
  // The room at the left fits the longest tick text and the axis label. The room at the right fits the colour bar,
  // its tick text and the text above it.
  const m = {
    l: Math.max(60, Math.ceil(yAxis.widest + 33)),
    r: Math.max(72, Math.ceil(zAxis.widest + BAR.gap + BAR.width + BAR.tick + 12), Math.ceil(BAR.gap + zHeadWidth + 4)),
    t: zHead ? 32 : yAxis.factor ? 28 : 10,
    b: 50,
  };
  const w = W - m.l - m.r;
  const h = height - m.t - m.b;
  const X = scaler(xd, [0, w], xlog);
  const Y = scaler(yd, [h, 0], false);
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
  const inside = (p, size) => p >= -0.5 && p <= size + 0.5;
  // Minor ticks closer than 4 px make a grey band. Then the axis has no minor ticks.
  const minor = (domain, major, log, scale, size) => {
    const out = minorTicks(domain, major, log).map(scale).filter((p) => inside(p, size)).sort((a, b) => a - b);
    for (let i = 1; i < out.length; i += 1) if (Math.abs(out[i] - out[i - 1]) < 4) return [];
    return out;
  };
  const xMinor = minor(xd, xTicks, xlog, X, w);
  const yMinor = minor(yd, yTicks, false, Y, h);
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
      cells.push(<rect key={`${i}-${j}`} x={x0} y={y0} width={cw + 0.5} height={ch + 0.5} fill={none ? BLANK : colorAt(stops, v / top)} />);
      if (hatch && hatch(i, j)) cells.push(<rect key={`h${i}-${j}`} x={x0} y={y0} width={cw} height={ch} fill={`url(#${id}h)`} opacity={0.55} />);
    }
  const pickBox = pick ? [X(ex[pick[0]]), Y(ey[pick[1] + 1]), X(ex[pick[0] + 1]) - X(ex[pick[0]]), Y(ey[pick[1]]) - Y(ey[pick[1] + 1])] : null;
  return (
    <figure className="chart-block">
      {title ? <figcaption>{typeof title === "string" ? <Chem text={title} /> : title}</figcaption> : null}
      <div ref={ref}>
      <svg viewBox={`0 0 ${W} ${height}`} width={W} height={height} role="img" aria-label={typeof title === "string" ? title : "Map"}>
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
          {pickBox ? (
            // A white line under the black line: the selected cell stays clear on dark and on light colours.
            <g fill="none">
              <rect x={pickBox[0]} y={pickBox[1]} width={pickBox[2]} height={pickBox[3]} stroke="#fff" strokeWidth={3.5} />
              <rect x={pickBox[0]} y={pickBox[1]} width={pickBox[2]} height={pickBox[3]} stroke={COLORS.ink} strokeWidth={1.8} />
            </g>
          ) : null}
          {xMinor.map((p, i) => (
            <line key={"xm" + i} x1={p} x2={p} y1={h} y2={h + 3} stroke={COLORS.ink} strokeWidth={0.8} />
          ))}
          {yMinor.map((p, i) => (
            <line key={"ym" + i} x1={-3} x2={0} y1={p} y2={p} stroke={COLORS.ink} strokeWidth={0.8} />
          ))}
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
          <g transform={`translate(${w + BAR.gap},0)`} className="colour-bar">
            <rect width={BAR.width} height={h} fill={`url(#${id}g)`} stroke={COLORS.ink} />
            {zAxis.ticks.map((t, i) => (
              <g key={t} transform={`translate(0,${h - (t / top) * h})`}>
                <line x1={BAR.width} x2={BAR.width + BAR.tick} stroke={COLORS.ink} />
                {zShown[i] ? <MathText className="tick-text" data-axis="z" text={zAxis.labels[i]} size={TEXT.tick} x={BAR.width + BAR.tick + 3} y={0.322 * TEXT.tick} /> : null}
              </g>
            ))}
            {zHead ? <MathText className="axis-factor" data-axis="z" text={zHead} size={TEXT.tick} x={0} y={-14} textAnchor="start" /> : null}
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
      {keys ? <MapKey keys={keys} /> : null}
    </figure>
  );
}
