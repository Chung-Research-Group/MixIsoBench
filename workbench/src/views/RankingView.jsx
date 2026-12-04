import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, num, screenReason } from "../shared/format.js";
import { Num, RowPick, SortTh, pctValue, sortRows, useKeepInView, useSort } from "../shared/table.jsx";
import { Callout, Disclosure, Empty, PageHead, Panel, Segmented, Tag, Term } from "../shared/ui.jsx";

// The Ranking view: the errors of the workflows against the measured binary loadings.
//   report           the results at the selected temperature (for the screening result of each workflow)
//   bench            the comparison with the binary data, or null without a Binary data table
//   names            the names of the two gases
//   wf, onWorkflow   the selected workflow (a row of the table) and its setter
//   onExplore        open the maps of a workflow in the Explore section
//   onGo             open a view: "data" (step 1), "models" (step 2), "consensus"
//   onSave           save a text as a file

// The three files of the comparison: the file name, the field of ``bench`` with its text, and what the file contains.
const DOWNLOADS = [
  ["predictions.csv", "predictions_csv", "Each workflow at each binary data point: prediction, reference and error"],
  ["scores.csv", "scores_csv", "MAE and MAPE of each workflow on its data points inside the pure-component range"],
  ["comparison.csv", "comparison_csv", "MAE, MAPE and rank of each workflow on the common data points"],
];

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

// Why a workflow is not ranked: the counts of its binary data points that the comparison cannot use.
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

const LEAD = "The errors of the workflows against the measured binary loadings.";

// The view without a ranking: what the ranking needs, and the way to step 1.
function NoRanking({ title, onGo, children }) {
  return (
    <div className="view stack tables-view">
      <PageHead title="Ranking" lead={LEAD} />
      <div id="ranking-empty">
        <Empty
          title={title}
          action={onGo ? { label: "Go to step 1: Data", onClick: () => onGo("data") } : null}
          footer={
            onGo ? (
              <p className="tables-empty-more">
                No measurement yet? The Consensus section lists the <button type="button" className="text-button" onClick={() => onGo("consensus")}>points to measure</button>.
              </p>
            ) : null
          }
        >
          {children}
        </Empty>
      </div>
    </div>
  );
}

export default function RankingView({ report, bench, names, wf, onWorkflow, onExplore, onGo, onSave }) {
  const [metric, setMetric] = useState("mape");
  const [sort, onSort] = useSort(["rank", 1]);
  const box = useKeepInView(wf);
  if (!bench)
    return (
      <NoRanking title="No binary data" onGo={onGo}>
        The ranking compares each workflow with measured loadings of the mixture. Load a Binary data table with the columns q1_ref_mol_kg and q2_ref_mol_kg in step 1, then run again.
      </NoRanking>
    );
  const all = bench.rows || [];
  const refs = (row) => fin(row.q1_ref_mol_kg) || fin(row.q2_ref_mol_kg);
  if (!bench.rows_omitted && !all.some(refs))
    return (
      <NoRanking title="No binary reference loadings" onGo={onGo}>
        The Binary data table has no values in q1_ref_mol_kg or q2_ref_mol_kg. Fill in the measured loadings in step 1, then run again.
      </NoRanking>
    );

  const rankKey = metric + "_rank";
  const show = metric === "mape" ? pctValue : (v) => <Num v={v} />;
  const unit = metric === "mape" ? "%" : "mol/kg";
  const compared = bench.ranking.filter((r) => r.in_common_group);
  const nCommon = compared.length ? compared[0].n_common : 0;
  const nStates = bench.ranking.length ? bench.ranking[0].n_states : 0;

  // A data point is in the error if every compared workflow predicts it inside its pure-component range.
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
  const selected = bench.ranking.find((r) => r.workflow === wf);

  return (
    <div className="view stack tables-view">
      <PageHead
        title="Ranking"
        lead={LEAD}
        actions={
          <span className="tables-downloads" id="ranking-downloads" role="group" aria-label="Download">
            <span aria-hidden="true">Download</span>
            {DOWNLOADS.map(([name, field, what]) => (
              <button key={name} type="button" className="text-button" title={what} onClick={() => onSave(name, bench[field])}>{name}</button>
            ))}
          </span>
        }
      />

      {/* Without a common data point, the table has no error and no rank. */}
      {nCommon ? null : (
        <Callout
          id="ranking-caption"
          tone="warn"
          title={<Term id="ranking">No error metric</Term>}
          action={compared.length && fewer.length && onGo ? { label: "Go to step 2: Models", onClick: () => onGo("models") } : null}
        >
          {!compared.length ? (
            "No workflow predicts a binary data point with reference loadings inside its pure-component range."
          ) : (
            <>
              No binary data point is inside the pure-component range of every compared workflow.
              {fewer.length ? ` Fewer data points are in range for ${listText(fewer.map((r) => `${r.workflow} (${r.n_supported} of ${r.n_states})`))}. Remove one or more of them from the selection in step 2 and run again.` : ""}
            </>
          )}
        </Callout>
      )}

      <Panel
        id="ranking-panel"
        flush
        title="Workflows ranked by error"
        note={
          nCommon ? (
            <span id="ranking-caption">
              The errors use {nStates === 1 ? "the only binary data point" : `${nCommon} of ${nStates} binary data points`} (<Term id="ranking">common data points</Term>).
              {compared.length < 2 ? " A rank needs two compared workflows or more." : ""}
            </span>
          ) : null
        }
        actions={<Segmented small label="Metric" value={metric} onChange={setMetric} options={[{ value: "mape", label: "MAPE" }, { value: "mae", label: "MAE (mol/kg)" }]} />}
      >
        <div className="table-wrap" ref={box}>
          <table className="grid-table result-table" id="ranking-table">
            <thead>
              <tr>
                <SortTh id="rank" sort={sort} onSort={onSort} rowSpan={2} label="Sort by rank">Rank</SortTh>
                <th rowSpan={2}>Workflow</th>
                <th colSpan={4} className="group">
                  <span>{metric === "mape" ? <Term id="mape">MAPE</Term> : <Term id="mae">MAE</Term>} ({unit})</span>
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
                  <tr key={r.workflow} className={(r.workflow === wf ? "is-current" : "") + (r.in_common_group ? "" : " is-unscored")} title={why ? `Not ranked: ${why}` : undefined} onClick={() => onWorkflow(r.workflow)}>
                    <td className="num">{r[rankKey] || "–"}</td>
                    <td>
                      <span className="wf-line">
                        <RowPick id={r.workflow} />
                        {r.workflow === report.representative ? <Tag kind="rep"><Term id="representative">representative</Term></Tag> : null}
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
                        Not ranked: {why}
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
      </Panel>

      {/* The selected row of the table. */}
      <Panel
        id="ranking-selected"
        title={<>Selected workflow: {wf}</>}
        note={!selected ? null : selected[rankKey] ? `Rank ${selected[rankKey]} of ${compared.length}` : selected.in_common_group ? null : "Not ranked"}
        actions={onExplore ? <button type="button" className="button" id="ranking-explore" onClick={() => onExplore(wf)}>Explore this workflow</button> : null}
      >
        <Disclosure id="ranking-states" label="Predicted against reference" summary={`${nScored} of ${plural(current.length, "data point")} in the error`}>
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
                    ["In the error", c ? COLORS.c2 : COLORS.c1, pts.filter(scored)],
                    ["Not in the error", COLORS.rule, pts.filter((row) => !scored(row))],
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
                          <th key={c + "e"} className="num" title="Absolute percentage error">Error (%)</th>,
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
                            <td className="state-status">{ok ? <Tag kind="ok">in the error</Tag> : group.has(row.workflow) && row.status === "ok" ? "not common" : statusText(row.status)}</td>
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
      </Panel>
    </div>
  );
}
