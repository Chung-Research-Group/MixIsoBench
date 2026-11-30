import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { pct, screenReason, shortForm } from "../format.js";
import { Disclosure, ModelLink, NumberField, Segmented, Switch, Tag, Term } from "../ui.jsx";
import { Chem } from "../charts/MathText.jsx";

// An energy in kJ/mol with one decimal and a true minus sign.
const kj = (v) => v.toFixed(1).replace("-", "−");

// The table shows the primary columns or all columns. The page keeps the choice until it is loaded again.
let allColumns = false;

export default function ScreenView({ report, across, names, wf, onWorkflow, screen, onScreen, overrides, onOverride, onResetOverrides }) {
  const [log, setLog] = useState(true);
  const [all, setAll] = useState(allColumns);
  const admitted = report.table.filter((t) => t.admitted).length;
  const current = report.table.find((t) => t.workflow === wf);
  const w = report.workflows.indexOf(wf);
  const passed = across ? Object.fromEntries(across.workflows.map((row) => [row.workflow, row.n_admitted])) : null;
  const manual = Object.keys(overrides).length;
  const fit = report.temperature_fit;
  return (
    <div className="view">
      <div className="view-controls screen-bar">
        <span id="screen-count">
          {admitted} of {report.table.length} admitted, <Term id="limit">NRMSE limit</Term> {pct(report.limit)}
        </span>
        <Disclosure id="screen-limits" label="Limits" summary={`factor ${screen.factor}, floor ${screen.floor}%` + (manual ? `, ${manual} manual ${manual > 1 ? "choices" : "choice"}` : "")}>
          <NumberField label={<Term id="limit">NRMSE factor</Term>} value={screen.factor} min={0} step={0.5} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ factor: parseFloat(v) })} width={84} />
          <NumberField label={<Term id="limit">NRMSE floor (%)</Term>} value={screen.floor} min={0} step={0.25} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ floor: parseFloat(v) })} width={84} />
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
      <div className="table-wrap">
        {/* With the primary columns, the model form has its own cell. With all columns, it is below the workflow ID. */}
        <table className={"grid-table" + (all ? " all-columns" : "")} id="screen-table">
          <thead>
            <tr>
              <th>Use</th>
              <th colSpan={all ? 1 : 2}>Workflow</th>
              <th className="num"><Term id="nrmse">NRMSE</Term> <Chem text={names[0]} /></th>
              <th className="num"><Term id="nrmse">NRMSE</Term> <Chem text={names[1]} /></th>
              {all ? <th className="num"><Term id="outside">Outside pure range</Term></th> : null}
              {all && across ? <th className="num"><Term id="passed">Temperatures passed</Term></th> : null}
              {all && fit === "sites" ? <th><Term id="energy">ΔU</Term> (kJ/mol)</th> : null}
              {all && fit === "heat" ? <th><Term id="heat" note={`Reference temperature of this run: ${report.reference_temperature} K.`}>ΔH</Term> (kJ/mol)</th> : null}
              <th><Term id="screen">Screen</Term></th>
            </tr>
          </thead>
          <tbody>
            {report.table.map((t) => (
              <tr key={t.workflow} className={t.workflow === wf ? "is-current" : ""} title={t.reasons.join("; ")} onClick={(e) => e.target.tagName !== "INPUT" && onWorkflow(t.workflow)}>
                <td>
                  <input type="checkbox" checked={t.admitted} aria-label={`Use ${t.workflow}`} onChange={(e) => onOverride(t.workflow, e.target.checked)} />
                </td>
                <td>
                  <span className="wf-label">{t.workflow}</span>
                  {t.workflow === "Wilkins_selected" && report.wilkins_choice?.wilkins_pure_models && <small className="wf-family">
                    {[report.wilkins_choice.wilkins_pure_models, report.wilkins_choice.wilkins_pure_basis, report.wilkins_choice.wilkins_pairing, report.wilkins_choice.wilkins_selection_basis].filter(Boolean).map((x) => String(x).replaceAll("_", " ")).join(", ")}
                  </small>}
                  {all ? <span className="wf-family"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></span> : null}
                </td>
                {all ? null : <td className="wf-form"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></td>}
                <td className="num">{pct(t.nrmse[0])}</td>
                <td className="num">{pct(t.nrmse[1])}</td>
                {all ? <td className="num">{t.n_extrapolated} / {t.n_states}</td> : null}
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
