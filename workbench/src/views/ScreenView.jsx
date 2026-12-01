import { useEffect, useRef, useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { fin, num, pct, screenReason, shortForm } from "../format.js";
import { Disclosure, ModelLink, NumberField, Switch, Segmented, Tag, Term } from "../ui.jsx";
import { Chem } from "../charts/MathText.jsx";

// Parts that the Screen, Consensus and Ranking tables share.

// A percentage without the percent sign, for a column that has the unit in its heading.
export const pctValue = (v, digits = 2) => (fin(v) ? pct(v, digits).slice(0, -1) : "–");

// A number as num() gives it, with a power of ten in place of the e notation: 1.45e-4 gives 1.45×10⁻⁴.
export function Num({ v, digits = 3 }) {
  const text = num(v, digits);
  const e = /^(-?[\d.]+)e([+-])(\d+)$/.exec(text);
  if (!e) return text.replace("-", "−");
  return (
    <>
      {e[1].replace("-", "−")}×10<sup>{(e[2] === "-" ? "−" : "") + e[3]}</sup>
    </>
  );
}

// The sort state of a table: [key, direction], with direction 1 for ascending and −1 for descending.
// A click on the sorted column turns the direction. A click on another column sorts it in its first direction.
export function useSort(initial) {
  const [sort, setSort] = useState(initial);
  const toggle = (key, first = 1) => setSort(([k, d]) => (k === key ? [key, -d] : [key, first]));
  return [sort, toggle];
}

// Sort rows by the value that ``get`` gives. Rows without a finite value stay at the end, in their order.
export function sortRows(rows, get, direction) {
  const keyed = rows.map((row, i) => [row, get(row), i]);
  return keyed
    .sort((a, b) => {
      const fa = fin(a[1]);
      const fb = fin(b[1]);
      if (fa !== fb) return fa ? -1 : 1;
      if (!fa || a[1] === b[1]) return a[2] - b[2];
      return direction * (a[1] - b[1]);
    })
    .map(([row]) => row);
}

// A column heading that sorts the table. The heading text is the button, so a keyboard can use it.
export function SortTh({ id, sort, onSort, first = 1, className = "num", label, children, ...rest }) {
  const on = sort[0] === id;
  const up = on && sort[1] > 0;
  return (
    <th className={className} aria-sort={on ? (up ? "ascending" : "descending") : undefined} {...rest}>
      <button type="button" className={"sort" + (on ? " is-on" : "")} aria-label={label} onClick={() => onSort(id, first)}>
        {children}
        <span className="sort-mark" aria-hidden="true">{on ? (up ? "▲" : "▼") : ""}</span>
      </button>
    </th>
  );
}

// The selected row stays visible in its scroll box when the selection changes (for example from the header).
// Only the box scrolls, not the page.
export function useKeepInView(key) {
  const box = useRef(null);
  useEffect(() => {
    const wrap = box.current;
    const row = wrap && wrap.querySelector("tbody tr.is-current");
    if (!row) return;
    const head = wrap.querySelector("thead");
    const room = wrap.getBoundingClientRect();
    const top = room.top + (head ? head.offsetHeight : 0);
    const place = row.getBoundingClientRect();
    if (place.top < top) wrap.scrollTop -= top - place.top;
    else if (place.bottom > room.bottom) wrap.scrollTop += place.bottom - room.bottom;
  }, [key]);
  return box;
}

// The workflow ID in a table row. The row selects the workflow on a click. The button gives the same to a keyboard.
export function RowPick({ id }) {
  return (
    <button type="button" className="wf-button">
      {id}
    </button>
  );
}

// An energy in kJ/mol with one decimal and a true minus sign.
const kj = (v) => v.toFixed(1).replace("-", "−");

// The table shows the primary columns or all columns. The page keeps the choice until it is loaded again.
let allColumns = false;

export default function ScreenView({ report, across, names, wf, onWorkflow, screen, onScreen, overrides, onOverride, onResetOverrides, onDownloadParameters, onGuide }) {
  const [log, setLog] = useState(true);
  const [all, setAll] = useState(allColumns);
  const [sort, onSort] = useSort(["order", 1]);
  const box = useKeepInView(wf);
  const admitted = report.table.filter((t) => t.admitted).length;
  const current = report.table.find((t) => t.workflow === wf);
  const w = report.workflows.indexOf(wf);
  const passed = across ? Object.fromEntries(across.workflows.map((row) => [row.workflow, row.n_admitted])) : null;
  const manual = Object.keys(overrides).length;
  const fit = report.temperature_fit;
  const order = new Map(report.table.map((t, i) => [t.workflow, i]));
  const value = { order: (t) => order.get(t.workflow), n1: (t) => t.nrmse[0], n2: (t) => t.nrmse[1] }[sort[0]];
  const rows = sortRows(report.table, value, sort[1]);
  const nAsym = report.table.filter((t) => t.n_asymmetric > 0).length;
  const nComposed = report.table.filter((t) => t.composed).length;
  return (
    <div className="view">
      <div className="view-controls screen-bar">
        <span id="screen-count">
          {admitted} of {report.table.length} admitted{report.nrmse_limit ? <>, <Term id="limit">NRMSE limit</Term> {pct(report.limit)}</> : <>, <Term id="limit">NRMSE limit</Term> off</>}
        </span>
        {onDownloadParameters ? (
          <span className="download-group" role="group" aria-label="Download">
            <span aria-hidden="true">Download</span>
            <button type="button" className="text-button" id="fit-parameters" title="The fitted parameters of every workflow, as JSON" onClick={onDownloadParameters}>Fit parameters</button>
          </span>
        ) : null}
        <Disclosure id="screen-limits" label="Limits" summary={(screen.nrmse_limit ? `NRMSE limit on, factor ${screen.factor}, floor ${screen.floor}%` : "NRMSE limit off") + (screen.gibbs_check ? ", symmetry test on" : "") + (manual ? `, ${manual} manual ${manual > 1 ? "choices" : "choice"}` : "")}>
          <Switch id="screen-nrmse-limit" label="Exclude by pure-fit NRMSE" checked={!!screen.nrmse_limit} onChange={(on) => onScreen({ nrmse_limit: on })} />
          <NumberField label={<Term id="limit">NRMSE factor</Term>} value={screen.factor} min={0} step={0.5} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ factor: parseFloat(v) })} width={84} />
          <NumberField label={<Term id="limit">NRMSE floor (%)</Term>} value={screen.floor} min={0} step={0.25} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ floor: parseFloat(v) })} width={84} />
          <p className="limit-line" id="screen-limit-line">
            {fin(report.best_nrmse) ? (
              <>
                The best pure-fit NRMSE is {pct(report.best_nrmse)}. Limit = max({report.factor} × {pct(report.best_nrmse)}, {pct(report.floor)}) = <b>{pct(report.limit)}</b>.
                {report.nrmse_limit ? "" : " The limit is off: it excludes no workflow."}
              </>
            ) : (
              "No workflow has a pure fit, so the screen has no limit."
            )}
          </p>
          <Switch id="screen-gibbs" label={<>Exclude if the <Term id="symmetry">response matrix is not symmetric</Term></>} checked={!!screen.gibbs_check} onChange={(on) => onScreen({ gibbs_check: on })} />
          <p className="limit-line" id="screen-symmetry-line">
            {nAsym} of {report.table.length} workflows fail the symmetry test at one tested state or more.{screen.gibbs_check ? "" : " The test is off: it excludes no workflow."}{" "}
            {onGuide ? <button type="button" className="text-button" id="consistency-guide-open" aria-haspopup="dialog" onClick={onGuide}>How the tests work</button> : null}
          </p>
          {nComposed ? <Switch id="screen-composed-votes" label={<><Term id="composed">Composed workflows</Term> vote in the consensus</>} checked={!!screen.composed_votes} onChange={(on) => onScreen({ composed_votes: on })} /> : null}
          {manual ? <button type="button" className="text-button" id="screen-reset" onClick={onResetOverrides}>Reset manual choices</button> : null}
        </Disclosure>
        <Switch
          id="screen-details"
          label="All columns"
          checked={all}
          onChange={(value) => {
            allColumns = value;
            setAll(value);
          }}
        />
      </div>
      <div className="table-wrap" ref={box}>
        {/* With the primary columns, the model form has its own column (below the workflow ID on a narrow screen). With all columns, it is below the workflow ID. */}
        <table className={"grid-table result-table" + (all ? " all-columns" : "")} id="screen-table">
          <thead>
            <tr>
              <th rowSpan={2} className="col-use">Use</th>
              <SortTh id="order" sort={sort} onSort={onSort} className="col-wf" rowSpan={2} label="Workflow, in the order of the list">Workflow</SortTh>
              {all ? null : <th rowSpan={2} className="col-form">Model</th>}
              <th colSpan={2} className="group">
                <span><Term id="nrmse">Pure-fit NRMSE</Term> (%)</span>
              </th>
              {all ? <th rowSpan={2} className="num"><Term id="outside">Outside pure range</Term></th> : null}
              {all ? <th rowSpan={2} className="num"><Term id="symmetry">Not symmetric</Term></th> : null}
              {all && across ? <th rowSpan={2} className="num"><Term id="passed">Temperatures passed</Term></th> : null}
              {all && fit === "sites" ? <th rowSpan={2}><Term id="energy">ΔU</Term> (kJ/mol)</th> : null}
              {all && fit === "heat" ? <th rowSpan={2}><Term id="heat" note={`Reference temperature of this run: ${report.reference_temperature} K.`}>ΔH</Term> (kJ/mol)</th> : null}
              <th rowSpan={2}><Term id="screen">Screen</Term></th>
            </tr>
            <tr>
              <SortTh id="n1" sort={sort} onSort={onSort} label={`Sort by the NRMSE of ${names[0]}`}><Chem text={names[0]} /></SortTh>
              <SortTh id="n2" sort={sort} onSort={onSort} label={`Sort by the NRMSE of ${names[1]}`}><Chem text={names[1]} /></SortTh>
            </tr>
          </thead>
          <tbody>
            {rows.map((t) => (
              <tr key={t.workflow} className={t.workflow === wf ? "is-current" : ""} title={t.reasons.join("; ") || undefined} onClick={(e) => e.target.tagName !== "INPUT" && onWorkflow(t.workflow)}>
                <td className="col-use">
                  <input type="checkbox" checked={t.admitted} aria-label={`Use ${t.workflow}`} onChange={(e) => onOverride(t.workflow, e.target.checked)} />
                </td>
                <td className="col-wf">
                  <span className="wf-line">
                    <RowPick id={t.workflow} />
                    {t.workflow === report.representative ? <Tag kind="rep">representative</Tag> : null}
                    {t.composed ? <Tag><Term id="composed">composed</Term></Tag> : null}
                  </span>
                  {t.workflow === "Wilkins_selected" && report.wilkins_choice?.wilkins_pure_models && <small className="wf-family">
                    {[report.wilkins_choice.wilkins_pure_models, report.wilkins_choice.wilkins_pure_basis, report.wilkins_choice.wilkins_pairing, report.wilkins_choice.wilkins_selection_basis].filter(Boolean).map((x) => String(x).replaceAll("_", " ")).join(", ")}
                  </small>}
                  <span className="wf-family wf-form-inline"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></span>
                </td>
                {all ? null : <td className="wf-form col-form"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></td>}
                <td className="num">{pctValue(t.nrmse[0])}</td>
                <td className="num">{pctValue(t.nrmse[1])}</td>
                {all ? <td className="num">{t.n_extrapolated} / {t.n_states}</td> : null}
                {all ? <td className="num" title={t.max_asymmetry != null ? `Largest |J12 − J21| / max |J|: ${t.max_asymmetry.toExponential(1)}` : undefined}>{t.n_asymmetric} / {t.n_checked}</td> : null}
                {all && across ? <td className="num">{passed[t.workflow]} / {across.temperatures.length}</td> : null}
                {all && fit === "sites" ? <td className="energy">{t.energy ? <Chem text={t.energy.map((sites, c) => `${names[c]} ${sites.map(kj).join(", ")}`).join("; ")} /> : "–"}</td> : null}
                {all && fit === "heat" ? <td className="energy">{t.heat ? <Chem text={t.heat.delta_h.map((v, c) => `${names[c]} ${kj(v)}`).join("; ")} /> : "–"}</td> : null}
                <td className="verdict">
                  <Tag kind={t.admitted ? "ok" : "out"}>{t.admitted ? "admitted" : "excluded"}</Tag>
                  {screenReason(t) ? <span className="reason">{screenReason(t)}</span> : null}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      <div className="view-controls section-bar">
        <h2 className="row-title">Pure-component limit of {wf}</h2>
        <Segmented small label="Axes" value={log ? "log" : "lin"} onChange={(v) => setLog(v === "log")} options={[{ value: "log", label: "Log" }, { value: "lin", label: "Linear" }]} />
      </div>
      <div className="cols2">
        {report.pure.map((p, c) => (
          <LineChart
            key={c}
            title={`${names[c]}, NRMSE ${pct(current.nrmse[c])}`}
            xlabel="Fugacity (bar)"
            ylabel="Loading (mol/kg)"
            xlog={log}
            ylog={log}
            legendAt="br"
            series={[
              { label: "Workflow", color: c ? COLORS.c2 : COLORS.c1, x: p.curve_f, y: p.curve[w], width: 2.4 },
              { label: "Pure data", color: COLORS.ref, x: p.f, y: p.q, points: true },
            ]}
          />
        ))}
      </div>
    </div>
  );
}
