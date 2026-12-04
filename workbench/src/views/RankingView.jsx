import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, num, screenReason } from "../shared/format.js";
import { Num, RowPick, SortTh, pctValue, sortRows, useKeepInView, useSort } from "../shared/table.jsx";
import { Disclosure, Empty, Segmented, Tag, Term } from "../shared/ui.jsx";

const DOWNLOADS = [["predictions.csv", "predictions_csv"], ["scores.csv", "scores_csv"], ["comparison.csv", "comparison_csv"]];

// The status of a prediction at a binary data point, in words.
const STATUS = {
  ok: "inside the pure-component range",
  extrapolated: "outside the pure-component range",
  outside_pure_range: "outside the pure-component range, no prediction",
  missing_pure_temperature: "no pure-component data at this temperature",
};
const statusText = (status) => STATUS[status] || String(status).replace(/_/g, " ");

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// A list of names as one text: "A", "A and B", "A, B and C".
const listText = (items) => (items.length < 2 ? items.join("") : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`);

// Why a workflow has no score: the counts of its binary data points that the comparison cannot use.
function notScored(r, rows) {
  if (!r.n_states) return "no binary data point";
  const parts = [];
  if (r.n_extrapolated) parts.push(`${r.n_extrapolated} of ${r.n_states} data points outside the pure-component range`);
  if (r.n_unavailable) {
    const kinds = [...new Set(rows.filter((row) => row.status !== "ok" && row.status !== "extrapolated").map((row) => statusText(row.status)))];
    parts.push(`${r.n_unavailable} without a prediction` + (kinds.length ? ` (${kinds.slice(0, 2).join("; ")})` : ""));
  }
  if (r.n_supported) parts.push(`${r.n_supported} without reference loadings`);
  return parts.length ? parts.join(", ") : r.excluded_reason.replace(/_/g, " ");
}

export default function RankingView({ report, bench, names, wf, onWorkflow, onSave }) {
  const [metric, setMetric] = useState("mape");
  const [sort, onSort] = useSort(["rank", 1]);
  const box = useKeepInView(wf);
  if (!bench)
    return (
      <div className="view">
        <Empty title="No binary reference loadings">Load Binary data with q1_ref_mol_kg and q2_ref_mol_kg, then Run. The Consensus view lists points to measure.</Empty>
      </div>
    );
  const all = bench.rows || [];
  const refs = (row) => fin(row.q1_ref_mol_kg) || fin(row.q2_ref_mol_kg);
  if (!bench.rows_omitted && !all.some(refs))
    return (
      <div className="view">
        <Empty title="No binary reference loadings">The Binary data table has no values in q1_ref_mol_kg or q2_ref_mol_kg. Fill in the measured loadings, then Run. The Consensus view lists points to measure.</Empty>
      </div>
    );

  const rankKey = metric + "_rank";
  const show = metric === "mape" ? pctValue : (v) => <Num v={v} />;
  const unit = metric === "mape" ? "%" : "mol/kg";
  const compared = bench.ranking.filter((r) => r.in_common_group);
  const nCommon = compared.length ? compared[0].n_common : 0;
  const nStates = bench.ranking.length ? bench.ranking[0].n_states : 0;

  // A data point is scored if every compared workflow predicts it inside its pure-component range.
  const group = new Set(compared.map((r) => r.workflow));
  const outOfCommon = new Set(all.filter((row) => group.has(row.workflow) && row.status !== "ok").map((row) => row.state_id));
  const scored = (row) => group.has(row.workflow) && row.status === "ok" && !outOfCommon.has(row.state_id);

  const value = {
    rank: (r) => r[rankKey],
    mean: (r) => r[metric].component_mean,
    q1: (r) => r[metric].q1,
    q2: (r) => r[metric].q2,
    q_total: (r) => r[metric].q_total,
    inrange: (r) => (r.n_states ? r.n_supported / r.n_states : null),
  }[sort[0]];
  const rows = sortRows(bench.ranking, (r) => (r.in_common_group ? value(r) : null), sort[1]);
  const current = all.filter((row) => row.workflow === wf);
  const nScored = current.filter(scored).length;
  const screenOf = (id) => report.table.find((t) => t.workflow === id);
  const fewer = compared.filter((r) => r.n_supported < r.n_states);

  const states = nStates === 1 ? "the only binary data point" : `the ${nCommon} of ${nStates} binary data points`;
  const rule = !compared.length ? (
    <><Term id="ranking">No error metric</Term>: no workflow predicts a binary data point with reference loadings inside its pure-component range.</>
  ) : !nCommon ? (
    <>
      <Term id="ranking">No error metric</Term>: no binary data point is inside the pure-component range of every compared workflow.
      {fewer.length ? ` Fewer data points are in range for ${listText(fewer.map((r) => `${r.workflow} (${r.n_supported} of ${r.n_states})`))}. Remove one or more of them from the selection and run again.` : ""}
    </>
  ) : (
    <>
      <Term id="ranking">Error metrics</Term> use only {states} that every compared workflow predicts inside its pure-component range.
      {compared.length < 2 ? " A rank needs two compared workflows or more." : ""}
    </>
  );

  return (
    <div className="view">
      <div className="view-controls ranking-bar">
        <Segmented label="Metric" value={metric} onChange={setMetric} options={[{ value: "mape", label: "MAPE" }, { value: "mae", label: "MAE (mol/kg)" }]} />
        <span className="download-group" id="ranking-downloads" role="group" aria-label="Download">
          <span aria-hidden="true">Download</span>
          {DOWNLOADS.map(([name, field]) => (
            <button key={name} type="button" className="text-button" onClick={() => onSave(name, bench[field])}>{name}</button>
          ))}
        </span>
      </div>
      <p className={"table-note" + (nCommon ? "" : " notice")} id="ranking-caption">
        {rule}
      </p>
      <div className="table-wrap" ref={box}>
        <table className="grid-table result-table" id="ranking-table">
          <thead>
            <tr>
              <SortTh id="rank" sort={sort} onSort={onSort} rowSpan={2} label="Sort by rank">Rank</SortTh>
              <th rowSpan={2}>Workflow</th>
              <th colSpan={4} className="group">
                <span>{metric === "mape" ? <Term id="mape">MAPE</Term> : "MAE"} ({unit})</span>
              </th>
              <SortTh id="inrange" sort={sort} onSort={onSort} first={-1} rowSpan={2} label="Sort by the data points inside the pure-component range">In pure-component range</SortTh>
              <th rowSpan={2}><Term id="screen">Screening</Term> at {report.temperature} K</th>
            </tr>
            <tr>
              <SortTh id="mean" sort={sort} onSort={onSort} label="Sort by the mean of the two gases">Mean</SortTh>
              <SortTh id="q1" sort={sort} onSort={onSort} label={`Sort by ${names[0]}`}><Chem text={names[0]} /></SortTh>
              <SortTh id="q2" sort={sort} onSort={onSort} label={`Sort by ${names[1]}`}><Chem text={names[1]} /></SortTh>
              <SortTh id="q_total" sort={sort} onSort={onSort} label="Sort by the total loading">Total</SortTh>
            </tr>
          </thead>
          <tbody>
            {rows.map((r) => {
              const s = screenOf(r.workflow);
              const why = r.in_common_group ? "" : notScored(r, all.filter((row) => row.workflow === r.workflow));
              return (
                <tr key={r.workflow} className={(r.workflow === wf ? "is-current" : "") + (r.in_common_group ? "" : " is-unscored")} title={why ? `Not scored: ${why}` : undefined} onClick={() => onWorkflow(r.workflow)}>
                  <td className="num">{r[rankKey] || "–"}</td>
                  <td>
                    <span className="wf-line">
                      <RowPick id={r.workflow} />
                      {r.workflow === report.representative ? <Tag kind="rep">representative</Tag> : null}
                    </span>
                  </td>
                  {r.in_common_group ? (
                    <>
                      <td className="num strong">{show(r[metric].component_mean)}</td>
                      <td className="num">{show(r[metric].q1)}</td>
                      <td className="num">{show(r[metric].q2)}</td>
                      <td className="num">{show(r[metric].q_total)}</td>
                    </>
                  ) : (
                    <td colSpan={4} className="unscored">
                      Not scored: {why}
                    </td>
                  )}
                  <td className="num">{r.n_supported} / {r.n_states}</td>
                  <td>
                    {s ? <Tag kind={s.retained ? "ok" : "out"}><Term id="screen" note={screenReason(s) ? `${r.workflow}: ${screenReason(s)}.` : ""}>{s.retained ? "retained" : "excluded"}</Term></Tag> : null}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>

      <Disclosure id="ranking-states" label="Predicted against reference" summary={`${wf}, ${nScored} of ${plural(current.length, "data point")} scored`}>
        {bench.rows_omitted ? (
          <p className="table-empty">The table of predictions is too large to show here. Download predictions.csv.</p>
        ) : (
          <>
            <div className="cols2">
              {[0, 1].map((c) => {
                const ref = `q${c + 1}_ref_mol_kg`;
                const pred = `q${c + 1}_pred_mol_kg`;
                const pts = current.filter((row) => fin(row[ref]) && fin(row[pred]));
                const hi = Math.max(1e-12, ...pts.map((row) => Math.max(row[ref], row[pred]))) * 1.08;
                const parts = [
                  ["Scored", c ? COLORS.c2 : COLORS.c1, pts.filter(scored)],
                  ["Not scored", COLORS.rule, pts.filter((row) => !scored(row))],
                ].filter(([, , part]) => part.length);
                return (
                  <LineChart
                    key={c}
                    title={`${names[c]} (mol/kg)`}
                    xlabel="Reference (mol/kg)"
                    ylabel="Predicted (mol/kg)"
                    xdomain={[0, hi]}
                    ydomain={[0, hi]}
                    height={300}
                    legendAt="br"
                    empty="No predicted data point with a reference loading"
                    series={[
                      { color: COLORS.rule, dash: "4 4", width: 1.4, x: [0, hi], y: [0, hi], legend: false },
                      ...parts.map(([label, color, part]) => ({ label, color, points: true, x: part.map((row) => row[ref]), y: part.map((row) => row[pred]) })),
                    ]}
                  />
                );
              })}
            </div>
            {current.length ? (
              <div className="table-wrap state-wrap">
                <table className="grid-table result-table" id="state-table">
                  <thead>
                    <tr>
                      <th rowSpan={2}>Data point</th>
                      <th rowSpan={2} className="num">T (K)</th>
                      <th rowSpan={2} className="num">P (bar)</th>
                      <th rowSpan={2} className="num">y<sub>1</sub></th>
                      {[0, 1].map((c) => (
                        <th key={c} colSpan={3} className="group">
                          <span><Chem text={names[c]} /></span>
                        </th>
                      ))}
                      <th rowSpan={2}>Status</th>
                    </tr>
                    <tr>
                      {[0, 1].map((c) => [
                        <th key={c + "r"} className="num">Ref. (mol/kg)</th>,
                        <th key={c + "p"} className="num">Pred. (mol/kg)</th>,
                        <th key={c + "e"} className="num">APE (%)</th>,
                      ])}
                    </tr>
                  </thead>
                  <tbody>
                    {current.map((row) => {
                      const ok = scored(row);
                      return (
                        <tr key={row.state_id} className={ok ? "" : "is-unscored"} title={row.detail || undefined}>
                          <td>{row.state_id}</td>
                          <td className="num">{num(row.T_K, 5)}</td>
                          <td className="num"><Num v={row.P_bar_abs} /></td>
                          <td className="num"><Num v={row.y1} /></td>
                          <td className="num"><Num v={row.q1_ref_mol_kg} digits={4} /></td>
                          <td className="num"><Num v={row.q1_pred_mol_kg} digits={4} /></td>
                          <td className="num">{pctValue(row.q1_abs_pct_error)}</td>
                          <td className="num"><Num v={row.q2_ref_mol_kg} digits={4} /></td>
                          <td className="num"><Num v={row.q2_pred_mol_kg} digits={4} /></td>
                          <td className="num">{pctValue(row.q2_abs_pct_error)}</td>
                          <td className="state-status">{ok ? <Tag kind="ok">scored</Tag> : group.has(row.workflow) && row.status === "ok" ? "not common" : statusText(row.status)}</td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            ) : null}
          </>
        )}
      </Disclosure>
    </div>
  );
}
