import { useEffect, useMemo, useState } from "react";
import { labelEvery, scaler, useWidth } from "../charts/scales.js";
import { Panel } from "../shared/ui.jsx";
import { FAMILY_ART } from "./setup/familyArt.js";

// A short history of the mixture models on the start view: the models of the library by the decade of their
// first paper (bars), and the first model of each family (dots on the line below). The data are the workflow
// table of the package (mixture_isotherms/data/workflows.csv), which the configuration of the page carries, and
// the first model of each family from the family figure (familyArt.js). The page needs no Python for it.

const TABLE = "mixture_isotherms/data/workflows.csv";

// The rows of a CSV text as arrays of cells. A cell in double quotes can hold commas and doubled quotes.
function parseCsv(text) {
  const rows = [];
  let row = [];
  let cell = "";
  let quoted = false;
  for (let i = 0; i < text.length; i += 1) {
    const ch = text[i];
    if (quoted) {
      if (ch !== '"') cell += ch;
      else if (text[i + 1] === '"') { cell += '"'; i += 1; }
      else quoted = false;
    } else if (ch === '"') quoted = true;
    else if (ch === ",") { row.push(cell); cell = ""; }
    else if (ch === "\n" || ch === "\r") {
      if (ch === "\r" && text[i + 1] === "\n") i += 1;
      row.push(cell);
      rows.push(row);
      row = [];
      cell = "";
    } else cell += ch;
  }
  if (cell || row.length) { row.push(cell); rows.push(row); }
  return rows.filter((r) => r.some((c) => c.trim()));
}

// The models of the library: a model is a family and a model form. Its year and authors are those of its earliest
// workflow. The result is { year, form, family, authors } for each model, by year and then by name.
function modelsOf(text) {
  const [head, ...rows] = parseCsv(String(text || "").replace(/^\uFEFF/, ""));
  if (!head) return [];
  const at = (name) => head.indexOf(name);
  const [family, form, year, authors] = [at("model_family"), at("model_form"), at("origin_year"), at("origin_authors")];
  if (family < 0 || form < 0 || year < 0) return [];
  const models = new Map();
  for (const r of rows) {
    const y = Number(r[year]);
    if (!Number.isFinite(y) || y < 1800) continue;
    const key = r[family] + "\u0000" + r[form];
    const known = models.get(key);
    if (!known || y < known.year) models.set(key, { year: y, form: r[form], family: r[family], authors: authors < 0 ? "" : r[authors] });
  }
  return [...models.values()].sort((a, b) => a.year - b.year || a.form.localeCompare(b.form));
}

// The width of a label in px. The canvas measures it in the font of the page; without a canvas, an estimate.
let canvas = null;
function textWidth(text, size, bold) {
  try {
    canvas = canvas || document.createElement("canvas");
    const ctx = canvas.getContext("2d");
    ctx.font = `${bold ? 600 : 400} ${size}px "Source Sans 3", system-ui, sans-serif`;
    return ctx.measureText(text).width;
  } catch {
    return text.length * size * 0.52;
  }
}

const SIZE = 13.5;      // label text, px
const ROW = 20;         // height of a row of labels, px
const GAP = 6;          // between a leader line and its label, px

// The rows of the milestone labels below the line. The milestones are placed from the latest to the earliest, each in
// the first row (from the line down) where its label touches no other label, its leader line crosses no label of a
// row above it, and no leader line of a row below it crosses its label. A label that would pass the right edge ends
// left of its leader line. As each label starts right of its own leader line, the earlier milestones end up lower,
// and their leader lines pass left of the labels above them. A milestone is clean if its row met these conditions
// and its label is inside the chart. On a narrow page, where some are not, the view lists the milestones instead.
function placeLabels(items, x, right) {
  const placed = [];
  for (const it of [...items].sort((a, b) => b.year - a.year)) {
    const xi = x(it.year);
    const w = textWidth(`${it.year}`, SIZE, true) + 5 + textWidth(it.family, SIZE, false);
    const leftOf = xi + GAP + w > right;
    const x0 = leftOf ? xi - GAP - w : xi + GAP;
    const x1 = x0 + w;
    const free = (row) => !placed.some((p) =>
      (p.row === row && x0 < p.x1 + 12 && x1 > p.x0 - 12)
      || (p.row < row && xi > p.x0 - 3 && xi < p.x1 + 3)
      || (p.row > row && p.xi > x0 - 3 && p.xi < x1 + 3));
    const last = placed.length ? Math.max(...placed.map((p) => p.row)) + 1 : 0;
    let row = 0;
    while (row < last && !free(row)) row += 1;
    placed.push({ ...it, xi, x0, x1, row, leftOf, clean: free(row) && x0 >= 0 });
  }
  return placed.sort((a, b) => a.year - b.year || a.row - b.row);
}

// The models of one decade in a box over the chart: the year, the model and its authors.
function DecadeTip({ bar, left, top, width, wide }) {
  return (
    <div className={"history-tip" + (wide ? " is-wide" : "")} id="history-tip" role="tooltip" style={{ left, top, width }}>
      <b>{bar.d}s: {bar.models.length} model{bar.models.length === 1 ? "" : "s"}</b>
      <ul>
        {bar.models.map((m) => (
          <li key={m.family + m.form}>
            <span className="history-year">{m.year}</span> {m.form}
            {m.authors ? <span className="history-tip-authors"> ({m.authors})</span> : null}
          </li>
        ))}
      </ul>
    </div>
  );
}

export default function StartHistory({ config }) {
  const [ref, W] = useWidth(900);
  // The decade whose models the box shows: a pointer over its bar, the focus on it, or a tap.
  const [active, setActive] = useState(null);
  const models = useMemo(() => modelsOf(config && config.package && config.package[TABLE]), [config]);
  // Escape, or a tap outside the bars, closes the list.
  useEffect(() => {
    if (active === null) return undefined;
    const close = (event) => event.key === "Escape" && setActive(null);
    const away = (event) => !(event.target.closest && event.target.closest(".history-decade-group")) && setActive(null);
    document.addEventListener("keydown", close);
    document.addEventListener("pointerdown", away);
    return () => {
      document.removeEventListener("keydown", close);
      document.removeEventListener("pointerdown", away);
    };
  }, [active]);
  if (!models.length) return null;
  const years = models.map((m) => m.year);

  const first = Math.min(...years);
  const last = Math.max(...years);
  const d0 = Math.floor(first / 10) * 10;
  const d1 = Math.floor(last / 10) * 10;
  const decades = [];
  for (let d = d0; d <= d1; d += 10) {
    const inside = models.filter((m) => Math.floor(m.year / 10) * 10 === d);
    decades.push({ d, n: inside.length, models: inside });
  }
  const top = Math.max(...decades.map((b) => b.n));

  const pad = 6;
  const x = scaler([d0 - 4, d1 + 14], [pad, W - pad]);
  const barTop = 36;
  const base = 98;
  const h = (n) => ((base - barTop) * n) / top;
  const centers = decades.map((b) => x(b.d + 5));
  const decadeLabels = decades.map((b) => `${b.d}s`);
  const showDecade = labelEvery(centers, decadeLabels.map((t) => textWidth(t, 12.5, false)), 8);
  const rail = base + 56;
  const milestones = placeLabels([...FAMILY_ART].sort((a, b) => a.year - b.year), x, W - pad);
  const onRail = milestones.every((m) => m.clean);
  const rows = Math.max(0, ...milestones.map((m) => m.row)) + 1;
  const firstRow = rail + 28;
  const H = onRail ? firstRow + (rows - 1) * ROW + 8 : base + 24;
  const summary = `Models of the library by decade of their first paper: ${decades.map((b) => `${b.d}s, ${b.n}`).join("; ")}. `
    + `First model of each family: ${milestones.map((m) => `${m.family}, ${m.authors} ${m.year}`).join("; ")}.`;

  return (
    <Panel id="start-history" className="start-history" title="A short history of mixture models" note={`The ${years.length} models of the library come from papers published from ${first} to ${last}. Point to or tap a bar to see its models.`}>
      <div className="history-chart" ref={ref}>
        <svg width={W} height={H} viewBox={`0 0 ${W} ${H}`} role="img" aria-label={summary}>
          <text className="history-key" x={pad} y={12}>Models by decade of their first paper</text>
          {decades.map((b, i) => {
            const xa = x(b.d) + 3;
            const xb = x(b.d + 10) - 3;
            const on = active === b.d;
            // A bar with models opens its list: the pointer over the column, the focus (Tab), or a tap.
            const events = b.n ? {
              tabIndex: 0,
              role: "button",
              "aria-label": `${b.d}s: ${b.n} model${b.n === 1 ? "" : "s"}. Show the list.`,
              "aria-describedby": on ? "history-tip" : undefined,
              onPointerEnter: (e) => e.pointerType === "mouse" && setActive(b.d),
              onPointerLeave: (e) => e.pointerType === "mouse" && setActive((v) => (v === b.d ? null : v)),
              // The focus opens the list only from the keyboard. A tap focuses the bar too, and the click then opens it.
              onFocus: (e) => e.currentTarget.matches(":focus-visible") && setActive(b.d),
              onBlur: () => setActive((v) => (v === b.d ? null : v)),
              onClick: (e) => (e.nativeEvent.pointerType === "mouse" ? setActive(b.d) : setActive((v) => (v === b.d ? null : b.d))),
            } : {};
            return (
              <g key={b.d} className={"history-decade-group" + (b.n ? " has-models" : "") + (on ? " is-on" : "")} {...events}>
                <rect className="history-hit" x={x(b.d)} y={barTop - 24} width={x(b.d + 10) - x(b.d)} height={base + 22 - (barTop - 24)} />
                {b.n ? <rect className="history-bar" x={xa} y={base - h(b.n)} width={Math.max(1, xb - xa)} height={h(b.n)} rx="2" /> : null}
                <text className="history-count" x={centers[i]} y={base - h(b.n) - 5} textAnchor="middle">{b.n}</text>
                {showDecade[i] ? <text className="history-decade" x={centers[i]} y={base + 16} textAnchor="middle">{decadeLabels[i]}</text> : null}
              </g>
            );
          })}
          <line className="history-axis" x1={x(d0)} x2={x(d1 + 10)} y1={base} y2={base} />
          {onRail ? <text className="history-key" x={pad} y={rail - 14}>First model of each family</text> : null}
          {onRail ? <line className="history-rail" x1={x(d0)} x2={x(d1 + 10)} y1={rail} y2={rail} /> : null}
          {onRail && milestones.map((m) => {
            const y = firstRow + m.row * ROW;
            return (
              <g key={m.family} className="history-milestone">
                <title>{`${m.family}. First model: ${m.authors} (${m.year})`}</title>
                <line className="history-leader" x1={m.xi} x2={m.xi} y1={rail + 4} y2={y - 4} />
                <circle className="history-dot" cx={m.xi} cy={rail} r="4.5" />
                <text className="history-label" x={m.leftOf ? m.x1 : m.x0} y={y} textAnchor={m.leftOf ? "end" : "start"}>
                  <tspan className="history-year">{m.year}</tspan>
                  <tspan dx="5">{m.family}</tspan>
                </text>
              </g>
            );
          })}
        </svg>
        {active !== null ? (() => {
          const i = decades.findIndex((b) => b.d === active);
          if (i < 0 || !decades[i].n) return null;
          // A long list goes in two columns where the page is wide enough.
          const wide = decades[i].n > 8 && W >= 720;
          const width = Math.min(wide ? 680 : 380, W - 8);
          const left = Math.max(0, Math.min(W - width, centers[i] - width / 2));
          return <DecadeTip bar={decades[i]} left={left} top={base + 24} width={width} wide={wide} />;
        })() : null}
      </div>
      {onRail ? null : (
        <div className="history-list-block">
          <p className="history-list-title">First model of each family</p>
          <ol className="history-list">
            {milestones.map((m) => (
              <li key={m.family}><span className="history-year">{m.year}</span> {m.family} <span className="history-authors">({m.authors})</span></li>
            ))}
          </ol>
        </div>
      )}
    </Panel>
  );
}
