import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { fin, num, pct, screenReason } from "../format.js";
import { Disclosure, Empty, Segmented, Tag, Term } from "../ui.jsx";
import { Chem } from "../charts/MathText.jsx";

const DOWNLOADS = [["predictions.csv", "predictions_csv"], ["scores.csv", "scores_csv"], ["comparison.csv", "comparison_csv"]];

export default function RankingView({ report, bench, names, wf, onWorkflow, onSave }) {
  const [metric, setMetric] = useState("mape");
  if (!bench || !bench.ranking.some((r) => r.in_common_group))
    return (
      <div className="view">
        <Empty title="No binary reference loadings">Load Binary states with q1_ref_mol_kg and q2_ref_mol_kg, then Run. The Consensus view lists states to measure.</Empty>
      </div>
    );
  const rankKey = metric + "_rank";
  const show = metric === "mape" ? pct : (v) => num(v, 3);
  const rows = [...bench.ranking].sort((a, b) => (a[rankKey] || 1e9) - (b[rankKey] || 1e9));
  const common = rows.find((r) => r.in_common_group);
  const current = (bench.rows || []).filter((row) => row.workflow === wf);
  const screenOf = (id) => report.table.find((t) => t.workflow === id);
  return (
    <div className="view">
      <div className="view-controls">
        <Segmented label="Metric" value={metric} onChange={setMetric} options={[{ value: "mape", label: "MAPE" }, { value: "mae", label: "MAE (mol/kg)" }]} />
        <span className="control-note" id="ranking-caption">
          {common.n_common} common state{common.n_common === 1 ? "" : "s"}
        </span>
        <span className="download-group" id="ranking-downloads" role="group" aria-label="Download">
          <span aria-hidden="true">Download</span>
          {DOWNLOADS.map(([name, field]) => (
            <button key={name} type="button" className="text-button" onClick={() => onSave(name, bench[field])}>{name}</button>
          ))}
        </span>
      </div>
      <div className="table-wrap">
        <table className="grid-table" id="ranking-table">
          <thead>
            <tr>
              <th className="num"><Term id="ranking">Rank</Term></th>
              <th>Workflow</th>
              <th className="num">Mean</th>
              <th className="num"><Chem text={names[0]} /></th>
              <th className="num"><Chem text={names[1]} /></th>
              <th className="num">Total</th>
              <th className="num">States</th>
              <th><Term id="screen">Screen</Term> at {report.temperature} K</th>
            </tr>
          </thead>
          <tbody>
            {rows.map((r) => {
              const s = screenOf(r.workflow);
              return (
                <tr key={r.workflow} className={r.workflow === wf ? "is-current" : ""} title={r.excluded_reason || undefined} onClick={() => onWorkflow(r.workflow)}>
                  <td className="num">{r[rankKey] || "–"}</td>
                  <td>
                    <span className="wf-label">{r.workflow}</span>
                    {r.workflow === report.representative ? <Tag kind="rep">representative</Tag> : null}
                  </td>
                  <td className="num strong">{show(r[metric].component_mean)}</td>
                  <td className="num">{show(r[metric].q1)}</td>
                  <td className="num">{show(r[metric].q2)}</td>
                  <td className="num">{show(r[metric].q_total)}</td>
                  <td className="num">{r.n_supported} / {r.n_states}</td>
                  <td>
                    {s ? <Tag kind={s.admitted ? "ok" : "out"}><Term id="screen" note={screenReason(s) ? `${r.workflow}: ${screenReason(s)}.` : ""}>{s.admitted ? "admitted" : "excluded"}</Term></Tag> : null}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>

      <Disclosure id="ranking-states" label="Predicted against reference" summary={`${wf}, ${current.length} state${current.length === 1 ? "" : "s"}`}>
        <div className="cols2">
          {[0, 1].map((c) => {
            const ref = `q${c + 1}_ref_mol_kg`;
            const pred = `q${c + 1}_pred_mol_kg`;
            const pts = current.filter((row) => fin(row[ref]) && fin(row[pred]));
            const hi = Math.max(1e-12, ...pts.map((row) => Math.max(row[ref], row[pred]))) * 1.08;
            return (
              <LineChart
                key={c}
                title={`${names[c]} (mol/kg)`}
                xlabel="Reference"
                ylabel="Predicted"
                xdomain={[0, hi]}
                ydomain={[0, hi]}
                height={300}
                legendAt="br"
                empty="No scored state"
                series={[
                  { color: COLORS.rule, dash: "4 4", width: 1.4, x: [0, hi], y: [0, hi], legend: false },
                  { label: wf, color: c ? COLORS.c2 : COLORS.c1, points: true, x: pts.map((row) => row[ref]), y: pts.map((row) => row[pred]) },
                ]}
              />
            );
          })}
        </div>
        {current.length ? (
          <div className="table-wrap" style={{ maxHeight: 300, marginTop: 12 }}>
            <table className="grid-table" id="state-table">
              <thead>
                <tr>
                  {["State", "T (K)", "P (bar)", "y1", `${names[0]} ref`, "pred", "APE", `${names[1]} ref`, "pred", "APE", "Status"].map((head, i) => (
                    <th key={i} className={i > 0 && i < 10 ? "num" : ""}><Chem text={head} /></th>
                  ))}
                </tr>
              </thead>
              <tbody>
                {current.map((row) => (
                  <tr key={row.state_id}>
                    <td>{row.state_id}</td>
                    <td className="num">{num(row.T_K, 5)}</td>
                    <td className="num">{num(row.P_bar_abs)}</td>
                    <td className="num">{num(row.y1)}</td>
                    <td className="num">{num(row.q1_ref_mol_kg, 4)}</td>
                    <td className="num">{num(row.q1_pred_mol_kg, 4)}</td>
                    <td className="num">{pct(row.q1_abs_pct_error)}</td>
                    <td className="num">{num(row.q2_ref_mol_kg, 4)}</td>
                    <td className="num">{num(row.q2_pred_mol_kg, 4)}</td>
                    <td className="num">{pct(row.q2_abs_pct_error)}</td>
                    <td>{row.status.replace(/_/g, " ")}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        ) : null}
      </Disclosure>
    </div>
  );
}
