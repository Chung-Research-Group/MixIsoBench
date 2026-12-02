import { useState } from "react";
import HeatMap from "../charts/HeatMap.jsx";
import IastBand from "./IastBand.jsx";
import { STOPS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, num, pct, screenReason } from "../shared/format.js";
import { Num, RowPick, pctValue, useKeepInView } from "../shared/table.jsx";
import { Disclosure, NumberField, Segmented, Tag, Term } from "../shared/ui.jsx";

// The smallest and the largest value of a list, as one text.
const range = (values, show) => {
  const v = values.filter(fin);
  if (!v.length) return "";
  const [lo, hi] = [Math.min(...v), Math.max(...v)];
  return lo === hi ? show(lo) : `${show(lo)} to ${show(hi)}`;
};

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The tag of a workflow in a table of the Consensus view: retained or excluded, with the reason in the bubble.
function ScreenTag({ row }) {
  const why = screenReason(row);
  return (
    <Tag kind={row.retained ? "ok" : "out"}>
      <Term id="screen" note={why ? `${row.workflow}: ${why}.` : ""}>{row.retained ? "retained" : "excluded"}</Term>
    </Tag>
  );
}

// The weights from the measured binary data points: the summary, the uncertainty of each gas and the table of weights.
function Calibrated({ cal, names, wf, onWorkflow, screen, onScreen, onOpenSurface }) {
  const shown = cal.workflows.filter((row) => row.weight >= 0.001);
  const rest = cal.workflows.length - shown.length;
  const unc = screen?.uncertainty || cal.uncertainty;
  const setUnc = (c, v) => {
    const x = parseFloat(v);
    if (!(x > 0)) return;
    const next = [...unc];
    next[c] = x;
    onScreen({ uncertainty: next });
  };
  const loo = cal.leave_one_out;
  return (
    <>
      <dl className="score calibrated-score" id="calibrated-score">
        <div>
          <dt>Binary data points</dt>
          <dd>{cal.states.length}</dd>
          <dd className="score-sub">at this temperature</dd>
        </div>
        <div>
          <dt><Term id="weight">Effective workflows</Term></dt>
          <dd>{num(cal.n_effective, 3)}</dd>
          <dd className="score-sub">1 / sum of squared weights</dd>
        </div>
        <div>
          <dt><Term id="loo">Error at a held-out data point</Term></dt>
          <dd className="score-pair">{loo.some(fin) ? loo.map((v, c) => <span key={c}><Chem text={names[c]} /> {fin(v) ? pct(v, 1) : "–"}</span>) : "–"}</dd>
          <dd className="score-sub">{cal.states.length > 1 ? "mean absolute percentage error" : "needs two binary data points"}</dd>
        </div>
        <div>
          <dt>Closest workflow</dt>
          <dd className="score-name">{cal.representative || "None"}</dd>
          <dd className="score-sub">{cal.representative ? `distance ${pct(cal.representative_distance)}` : "no workflow covers 95% of the grid"}</dd>
        </div>
      </dl>
      <div className="view-controls calibrated-bar">
        <NumberField label={<>Uncertainty of <Chem text={names[0]} /> (%)</>} value={unc[0]} min={0} step={1} onCommit={(v) => setUnc(0, v)} width={72} />
        <NumberField label={<>Uncertainty of <Chem text={names[1]} /> (%)</>} value={unc[1]} min={0} step={1} onCommit={(v) => setUnc(1, v)} width={72} />
        <button type="button" className="button" id="calibrated-surface" onClick={() => onOpenSurface("calibrated")}>Calibrated surface</button>
      </div>
      <p className="part-note" id="calibrated-note">
        Give the relative uncertainty of the measured loadings. A smaller value gives the weight to fewer workflows. The weights use only these binary data points, so check the calibrated surface at the pressures and compositions that you will use.
      </p>
      <div className="table-wrap">
        <table className="grid-table result-table" id="weight-table">
          <thead>
            <tr>
              <th>Workflow</th>
              <th>Model form</th>
              <th className="num"><Term id="weight">Weight</Term> (%)</th>
              <th className="num"><Chem text={names[0]} /> error (%)</th>
              <th className="num"><Chem text={names[1]} /> error (%)</th>
            </tr>
          </thead>
          <tbody>
            {shown.map((row) => (
              <tr key={row.workflow} className={row.workflow === wf ? "is-current" : ""} onClick={() => onWorkflow(row.workflow)}>
                <td><span className="wf-line"><RowPick id={row.workflow} /></span></td>
                <td>{row.form}</td>
                <td className="num">{pctValue(100 * row.weight, 1)}</td>
                <td className="num">{pctValue(row.error[0], 1)}</td>
                <td className="num">{pctValue(row.error[1], 1)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {rest ? <p className="table-empty">{plural(rest, "other retained workflow")} {rest === 1 ? "has" : "have"} a weight below 0.1%.</p> : null}
    </>
  );
}

// The consensus selectivity and its band at the measured binary data points, with the measured selectivity. With
// calibration, the last column is the selectivity at the data point from the weights of the other data points.
// The table of the binary data points as CSV text: measured and consensus values, the bands and the held-out
// calibrated selectivity.
function atStatesCsv(r, held) {
  const fields = ["state_id", "P_bar_abs", "y1", "q1_ref_mol_kg", "q2_ref_mol_kg", "selectivity_ref", "q1_consensus_mol_kg", "q1_low_mol_kg", "q1_high_mol_kg",
    "q2_consensus_mol_kg", "q2_low_mol_kg", "q2_high_mol_kg", "selectivity_consensus", "selectivity_low", "selectivity_high", "selectivity_calibrated_left_out"];
  const v = (x) => (fin(x) ? String(x) : "");
  const rows = (r.consensus.at_states || []).map((s) => [s.state_id, v(s.P), v(s.y1), v(s.q1_ref), v(s.q2_ref), v(s.S_ref), v(s.q1), v(s.q1_range[0]), v(s.q1_range[1]),
    v(s.q2), v(s.q2_range[0]), v(s.q2_range[1]), v(s.S), v(s.S_range[0]), v(s.S_range[1]), v(held[s.state_id])]);
  const quote = (x) => (/[",\n]/.test(String(x)) ? `"${String(x).replace(/"/g, '""')}"` : String(x));
  return [fields, ...rows].map((row) => row.map(quote).join(",")).join("\n") + "\n";
}

function AtStates({ r, onSave }) {
  const states = r.consensus.at_states || [];
  const cal = r.calibrated;
  const held = {};
  if (cal) cal.states.forEach((s, k) => (held[s.state_id] = cal.held_out_selectivity[k]));
  const measured = states.filter((s) => fin(s.S_ref));
  const inside = measured.filter((s) => s.S_ref >= s.S_range[0] && s.S_ref <= s.S_range[1]).length;
  return (
    <>
      <div className="view-controls measure-bar">
        <p className="part-note" id="at-states-note">
          {measured.length
            ? `The measured selectivity is inside the consensus band at ${inside} of ${measured.length} binary data points.`
            : "No binary data point has measured loadings of both gases."}
        </p>
        {onSave ? <button type="button" className="button" id="at-states-csv" onClick={() => onSave(`selectivity_at_binary_states_${r.temperature}K.csv`, atStatesCsv(r, held))}>Download table</button> : null}
      </div>
      <div className="table-wrap">
        <table className="grid-table result-table" id="at-states-table">
          <thead>
            <tr>
              <th className="num">P (bar)</th>
              <th className="num">y<sub>1</sub></th>
              <th className="num">Measured</th>
              <th className="num"><Term id="consensus">Consensus</Term></th>
              <th className="num"><Term id="selectivity">Band</Term></th>
              {cal ? <th className="num"><Term id="loo">Calibrated, data point held out</Term></th> : null}
            </tr>
          </thead>
          <tbody>
            {states.map((s) => (
              <tr key={s.state_id}>
                <td className="num"><Num v={s.P} /></td>
                <td className="num"><Num v={s.y1} /></td>
                <td className="num">{fin(s.S_ref) ? <Num v={s.S_ref} /> : "–"}</td>
                <td className="num"><Num v={s.S} /></td>
                <td className="num"><Num v={s.S_range[0]} /> to <Num v={s.S_range[1]} /></td>
                {cal ? <td className="num">{fin(held[s.state_id]) ? <Num v={held[s.state_id]} /> : "–"}</td> : null}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </>
  );
}

export default function ConsensusView({ report, across, names, wf, onWorkflow, gridLog, onOpenSurface, onDownloadStates, onDownloadIast, onIastDiagrams, showBand, onShowBand, screen, onScreen, onSave }) {
  const [which, setWhich] = useState("spread");
  const box = useKeepInView(wf);
  const r = report;
  const sum = r.spread_summary;
  const forms = Object.keys(r.forms).length;
  const nRetained = r.table.filter((t) => t.retained).length;
  const rep = r.representative ? r.table.find((t) => t.workflow === r.representative) : null;
  const ranked = r.table.filter((t) => fin(t.distance)).sort((a, b) => a.distance - b.distance);
  const z = r.consensus[which];
  const flat = z.flat().filter(fin);
  const spread1 = (v) => pct(v, 1);
  const states = r.suggestions;
  return (
    <div className="view">
      <div className="score-box" id="consensus-score">
        <dl className="score">
          <div>
            <dt><Term id="representative">Representative</Term></dt>
            <dd className="score-name">{rep ? rep.workflow : "None"}</dd>
            <dd className="score-sub">{rep ? `distance ${pct(rep.distance)}` : forms ? "no retained workflow covers 95% of the grid" : "no retained workflow"}</dd>
          </div>
          <div>
            <dt>Retained workflows</dt>
            <dd>
              {nRetained} <small>of {r.table.length}</small>
            </dd>
            <dd className="score-sub">
              <Term id="consensus">{plural(forms, "model form")}</Term> in the consensus
            </dd>
          </div>
          <div>
            <dt><Term id="spread">Median spread</Term></dt>
            <dd>{sum ? pct(sum.median, 1) : "–"}</dd>
            <dd className="score-sub">{sum ? `largest ${pct(sum.max, 1)}` : "no spread"}</dd>
          </div>
          <div>
            <dt>Spread below 5%</dt>
            <dd>{sum ? pct(100 * sum.fraction_below_5, 0) : "–"}</dd>
            <dd className="score-sub">of the grid points</dd>
          </div>
        </dl>
        <div className="score-foot">
          <p className="caution">
            <Term id="consensus">Agreement between models is not evidence of accuracy.</Term>
            {forms && forms < 3 ? ` Only ${plural(forms, "model form")} contributed.` : ""}
            {r.workflows.includes("Wilkins_selected") ? " The Wilkins selection uses the same family of site equations and adds no consensus vote." : ""}
          </p>
          <span className="score-actions">
            <button type="button" className="button" onClick={() => onOpenSurface("consensus")} disabled={!forms}>Consensus surface</button>
            {rep ? <button type="button" className="button" onClick={() => onOpenSurface(rep.workflow)}>{rep.workflow} surface</button> : null}
            {r.calibrated ? <button type="button" className="button" onClick={() => onOpenSurface("calibrated")}>Calibrated surface</button> : null}
          </span>
        </div>
      </div>

      {forms ? null : (
        <p className="notice" id="consensus-none">
          No workflow is retained, so there is no consensus. Change the limits or the check boxes on the Screening view.
        </p>
      )}

      <Disclosure
        id="consensus-iast"
        label="IAST with the band"
        summary="The IAST selectivity and the 16–84% band of the retained model forms"
        defaultOpen
      >
        <IastBand report={r} names={names} onDownload={onDownloadIast} onDiagrams={onIastDiagrams} showBand={showBand} onShowBand={onShowBand} />
      </Disclosure>

      <div className="cols2">
        <div>
          <div className="view-controls">
            <h2 className="row-title"><Term id="spread">Spread between forms</Term></h2>
            <Segmented small label="Gas" value={which} onChange={setWhich} options={[{ value: "spread", label: "Both" }, { value: "spread_1", label: <Chem text={names[0]} /> }, { value: "spread_2", label: <Chem text={names[1]} /> }]} />
          </div>
          <HeatMap
            x={r.P}
            y={r.y1}
            z={z}
            xlog={gridLog}
            xlabel="Total pressure (bar)"
            ylabel={`Gas mole fraction of ${names[0]}, y1`}
            stops={STOPS.spread}
            unit="%"
            zmax={Math.min(100, Math.max(5, ...flat))}
            marks={states.map((s) => ({ x: s.P, y: s.y1 }))}
            keys={states.length ? [{ kind: "ring", label: "Point to measure" }] : undefined}
          />
        </div>
        <Disclosure id="consensus-distance" label="Distance to consensus" summary={`${plural(ranked.length, "workflow")}${ranked.length ? ", " + range(ranked.map((t) => t.distance), pct) : ""}`} defaultOpen>
          {ranked.length ? (
            <div className="table-wrap" ref={box}>
              <table className="grid-table result-table" id="distance-table">
                <thead>
                  <tr>
                    <th>Workflow</th>
                    <th className="num"><Term id="distance">Distance</Term> (%)</th>
                    <th>Screening</th>
                  </tr>
                </thead>
                <tbody>
                  {ranked.map((t) => (
                    <tr key={t.workflow} className={t.workflow === wf ? "is-current" : ""} onClick={() => onWorkflow(t.workflow)}>
                      <td>
                        <span className="wf-line">
                          <RowPick id={t.workflow} />
                          {t.workflow === r.representative ? <Tag kind="rep">representative</Tag> : null}
                        </span>
                      </td>
                      <td className="num">{pctValue(t.distance)}</td>
                      <td>
                        <ScreenTag row={t} />
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : (
            <p className="table-empty">No workflow has a distance. The distance needs a consensus surface.</p>
          )}
        </Disclosure>
      </div>

      <Disclosure
        id="consensus-calibrated"
        label="Calibrated with binary data"
        summary={r.calibrated ? `${plural(r.calibrated.states.length, "data point")}, ${num(r.calibrated.n_effective, 2)} effective workflows` : "No binary data point at this temperature"}
        defaultOpen={!!r.calibrated}
      >
        {r.calibrated ? (
          <Calibrated cal={r.calibrated} names={names} wf={wf} onWorkflow={onWorkflow} screen={screen} onScreen={onScreen} onOpenSurface={onOpenSurface} />
        ) : (
          <p className="part-note" id="calibrated-none">
            Load measured binary loadings at this temperature as Binary data on the Data view and run again. The page then gives each retained workflow a weight from its error at these data points. One or two data points at the conditions of interest can be sufficient: use Points to measure to choose them.
          </p>
        )}
      </Disclosure>

      {r.consensus.at_states && r.consensus.at_states.length ? (
        <Disclosure
          id="consensus-at-states"
          label="Selectivity at the binary data points"
          summary={`${plural(r.consensus.at_states.length, "data point")}, (x1/x2) / (y1/y2)`}
          defaultOpen
        >
          <AtStates r={r} onSave={onSave} />
        </Disclosure>
      ) : null}

      {across ? (
        <Disclosure id="consensus-across" label="Across temperatures" summary={`${across.temperatures.length} temperatures, median spread ${range(across.reports.map((t) => (t.spread_summary ? t.spread_summary.median : null)), spread1) || "–"}`}>
          <p className="part-note" id="across-note">
            {across.n_everywhere} of {across.workflows.length} workflows <Term id="passed">pass screening at every temperature</Term>.
            {across.representative ? (
              <>
                {" "}Closest to the consensus on average:{" "}
                <button type="button" className="text-button" onClick={() => onWorkflow(across.representative)}>{across.representative}</button>
              </>
            ) : null}
          </p>
          <div className="table-wrap">
            <table className="grid-table result-table" id="across-table">
              <thead>
                <tr>
                  <th className="num">T (K)</th>
                  <th className="num">Retained</th>
                  <th>Representative</th>
                  <th className="num">Median spread (%)</th>
                  <th className="num">Largest spread (%)</th>
                  <th className="num">{wf} distance (%)</th>
                </tr>
              </thead>
              <tbody>
                {across.reports.map((rep_, i) => {
                  const mine = rep_.table.find((t) => t.workflow === wf);
                  return (
                    <tr key={rep_.temperature} className={i === across.index ? "is-current" : ""} onClick={() => across.onIndex(i)}>
                      <td className="num">
                        <button type="button" className="wf-button">{rep_.temperature}</button>
                      </td>
                      <td className="num">{rep_.table.filter((t) => t.retained).length} / {rep_.table.length}</td>
                      <td><span className="wf-label">{rep_.representative || "–"}</span></td>
                      <td className="num">{rep_.spread_summary ? pctValue(rep_.spread_summary.median, 1) : "–"}</td>
                      <td className="num">{rep_.spread_summary ? pctValue(rep_.spread_summary.max, 1) : "–"}</td>
                      <td className="num">
                        {mine && !mine.retained ? <span className="flag">excluded</span> : null}
                        {mine ? pctValue(mine.distance) : "–"}
                      </td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </Disclosure>
      ) : null}

      <Disclosure id="consensus-measure" label="Points to measure" summary={states.length ? `${plural(states.length, "point")}, spread ${range(states.map((s) => s.spread), spread1)}` : "No point"}>
        {states.length ? (
          <>
            <div className="view-controls measure-bar">
              <p className="part-note">The rings on the spread map show these grid points. The forms disagree most there.</p>
              <span className="measure-actions">
                <Term id="measure">Use of the table</Term>
                <button type="button" className="button" onClick={onDownloadStates}>Download table</button>
              </span>
            </div>
            <div className="table-wrap">
              <table className="grid-table result-table" id="suggestions">
                <thead>
                  <tr>
                    <th rowSpan={2} className="num">No.</th>
                    <th rowSpan={2} className="num">P (bar)</th>
                    <th rowSpan={2} className="num">y<sub>1</sub></th>
                    <th colSpan={2} className="group"><span>Fugacity (bar)</span></th>
                    <th rowSpan={2} className="num"><Term id="spread">Spread</Term> (%)</th>
                    <th colSpan={2} className="group">
                      <span><Term id="spread" note="The two values are the 16th and the 84th percentile of the form medians at the grid point.">Loading range</Term> (mol/kg)</span>
                    </th>
                  </tr>
                  <tr>
                    <th className="num"><Chem text={names[0]} /></th>
                    <th className="num"><Chem text={names[1]} /></th>
                    <th className="num"><Chem text={names[0]} /></th>
                    <th className="num"><Chem text={names[1]} /></th>
                  </tr>
                </thead>
                <tbody>
                  {states.map((s, i) => (
                    <tr key={i}>
                      <td className="num muted">{i + 1}</td>
                      <td className="num"><Num v={s.P} /></td>
                      <td className="num"><Num v={s.y1} /></td>
                      <td className="num"><Num v={s.P * s.y1} /></td>
                      <td className="num"><Num v={s.P * (1 - s.y1)} /></td>
                      <td className="num">{pctValue(s.spread, 1)}</td>
                      <td className="num"><Num v={s.q1_range[0]} /> to <Num v={s.q1_range[1]} /></td>
                      <td className="num"><Num v={s.q2_range[0]} /> to <Num v={s.q2_range[1]} /></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </>
        ) : (
          <p className="table-empty">No point. The list needs one retained workflow or more.</p>
        )}
      </Disclosure>
    </div>
  );
}
