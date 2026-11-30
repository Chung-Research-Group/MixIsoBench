import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { pct, screenReason, shortForm } from "../format.js";
import { NumberField, Segmented, Tag, Term } from "../ui.jsx";

// An energy in kJ/mol with one decimal and a true minus sign.
const kj = (v) => v.toFixed(1).replace("-", "−");

export default function ScreenView({ report, across, names, wf, onWorkflow, screen, onScreen, overrides, onOverride, onResetOverrides }) {
  const [log, setLog] = useState(true);
  const admitted = report.table.filter((t) => t.admitted).length;
  const current = report.table.find((t) => t.workflow === wf);
  const w = report.workflows.indexOf(wf);
  const passed = across ? Object.fromEntries(across.workflows.map((row) => [row.workflow, row.n_admitted])) : null;
  return (
    <div className="view">
      <div className="view-controls">
        <NumberField label={<Term id="limit">NRMSE factor</Term>} value={screen.factor} min={0} step={0.5} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ factor: parseFloat(v) })} width={84} />
        <NumberField label={<Term id="limit">NRMSE floor (%)</Term>} value={screen.floor} min={0} step={0.25} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ floor: parseFloat(v) })} width={84} />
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
              <th className="num"><Term id="nrmse">NRMSE</Term> {names[0]}</th>
              <th className="num"><Term id="nrmse">NRMSE</Term> {names[1]}</th>
              <th className="num"><Term id="outside">Outside pure range</Term></th>
              {across ? <th className="num"><Term id="passed">Temperatures passed</Term></th> : null}
              {report.temperature_fit === "sites" ? <th><Term id="energy">ΔU</Term> (kJ/mol)</th> : null}
              {report.temperature_fit === "heat" ? <th><Term id="heat" note={`Reference temperature of this run: ${report.reference_temperature} K.`}>ΔH</Term> (kJ/mol)</th> : null}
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
                  <span className="wf-family">{shortForm(t.form)}</span>
                </td>
                <td className="num">{pct(t.nrmse[0])}</td>
                <td className="num">{pct(t.nrmse[1])}</td>
                <td className="num">{t.n_extrapolated} / {t.n_states}</td>
                {across ? <td className="num">{passed[t.workflow]} / {across.temperatures.length}</td> : null}
                {report.temperature_fit === "sites" ? <td className="energy">{t.energy ? t.energy.map((sites, c) => `${names[c]} ${sites.map(kj).join(", ")}`).join("; ") : "–"}</td> : null}
                {report.temperature_fit === "heat" ? <td className="energy">{t.heat ? t.heat.delta_h.map((v, c) => `${names[c]} ${kj(v)}`).join("; ") : "–"}</td> : null}
                <td>
                  <Tag kind={t.admitted ? "ok" : "out"}>{t.admitted ? "admitted" : "excluded"}</Tag>
                  {screenReason(t) ? <span className="reason">{screenReason(t)}</span> : null}
                </td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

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
