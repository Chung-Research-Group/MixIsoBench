import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { pct, shortForm } from "../format.js";
import { NumberField, Segmented, Tag } from "../ui.jsx";

// Short reason codes keep the table compact; the full sentence is the row tooltip.
function flags(row) {
  const out = [];
  if (!row.reasons.length) return out;
  if (row.n_failed) out.push(`no prediction ${row.n_failed}/${row.n_states}`);
  if (row.n_negative) out.push(`negative eigenvalue ${row.n_negative}/${row.n_checked}`);
  if (row.reasons.some((r) => r.includes("NRMSE"))) out.push("pure fit");
  if (!out.length) out.push(row.reasons[0]);
  return out;
}

export default function ScreenView({ report, across, names, wf, onWorkflow, screen, onScreen, overrides, onOverride, onResetOverrides }) {
  const [log, setLog] = useState(true);
  const admitted = report.table.filter((t) => t.admitted).length;
  const current = report.table.find((t) => t.workflow === wf);
  const w = report.workflows.indexOf(wf);
  const passed = across ? Object.fromEntries(across.workflows.map((row) => [row.workflow, row.n_admitted])) : null;
  return (
    <div className="view">
      <div className="view-controls">
        <NumberField label="NRMSE factor" value={screen.factor} min={0} step={0.5} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ factor: parseFloat(v) })} width={84} />
        <NumberField label="NRMSE floor (%)" value={screen.floor} min={0} step={0.25} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ floor: parseFloat(v) })} width={84} />
        <span className="list-caption" id="screen-count" style={{ margin: 0 }}>
          {admitted} of {report.table.length} admitted, NRMSE limit {pct(report.limit)}
        </span>
        {Object.keys(overrides).length ? (
          <button type="button" className="text-button" onClick={onResetOverrides}>Reset manual choices</button>
        ) : null}
      </div>
      <div className="table-wrap">
        <table className="grid-table" id="screen-table">
          <thead>
            <tr>
              <th>Use</th>
              <th>Workflow</th>
              <th className="num">NRMSE {names[0]}</th>
              <th className="num">NRMSE {names[1]}</th>
              <th className="num">Outside pure range</th>
              {across ? <th className="num">Temperatures passed</th> : null}
              <th>Screen</th>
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
                  <span className="wf-family">{shortForm(t.form)}</span>
                </td>
                <td className="num">{pct(t.nrmse[0])}</td>
                <td className="num">{pct(t.nrmse[1])}</td>
                <td className="num">{t.n_extrapolated} / {t.n_states}</td>
                {across ? <td className="num">{passed[t.workflow]} / {across.temperatures.length}</td> : null}
                <td>
                  <Tag kind={t.admitted ? "ok" : "out"}>{t.admitted ? "admitted" : "excluded"}{t.overridden ? ", manual" : ""}</Tag>
                  {flags(t).map((f) => (
                    <span className="flag" key={f}>{f}</span>
                  ))}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="footnote">Admitted: a prediction at every grid state, no negative eigenvalue of the response matrix, and pure-fit NRMSE within the limit.</p>

      <div className="view-controls" style={{ marginTop: 18 }}>
        <h2 className="row-title" style={{ margin: 0 }}>Pure-component limit of {wf}</h2>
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
