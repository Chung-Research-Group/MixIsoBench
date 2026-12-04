import { useState } from "react";
import HeatMap from "../charts/HeatMap.jsx";
import IastBand, { iastChoice } from "./IastBand.jsx";
import { STOPS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, num, pct, screenReason } from "../shared/format.js";
import { Num, RowPick, pctValue, useKeepInView } from "../shared/table.jsx";
import { Callout, Disclosure, NumberField, PageHead, Panel, Segmented, Stat, Stats, Tag, Term } from "../shared/ui.jsx";

// The Consensus view: the detail behind the Overview. The first part is open: how much the retained models agree
// (key numbers, the spread map, the distance of each workflow to the consensus). The other parts are closed at
// first. Each closed part shows its present values in one line and opens with one click:
//   consensus-iast        the IAST selectivity against the band of the retained models
//   consensus-calibrated  the weights from the binary data points (only with binary data at this temperature)
//   consensus-at-states   the selectivity at the binary data points (only with binary data at this temperature)
//   consensus-measure     the points to measure
//   consensus-across      the temperatures of the run (only for two temperatures or more)

// The smallest and the largest value of a list, as one text.
const range = (values, show) => {
  const v = values.filter(fin);
  if (!v.length) return "";
  const [lo, hi] = [Math.min(...v), Math.max(...v)];
  return lo === hi ? show(lo) : `${show(lo)} to ${show(hi)}`;
};

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// A part of the view that is closed at first: a panel with its title and, while it is closed, its present values.
function Fold({ id, label, summary, children }) {
  return (
    <Panel flush className="consensus-fold">
      <Disclosure id={id} label={label} summary={summary}>{children}</Disclosure>
    </Panel>
  );
}

// The tag of a workflow in a table of the Consensus view: retained or excluded, with the reason in the bubble.
function ScreenTag({ row }) {
  const why = screenReason(row);
  return (
    <Tag kind={row.retained ? "ok" : "out"}>
      <Term id="screen" note={why ? `${row.workflow}: ${why}.` : ""}>{row.retained ? "retained" : "excluded"}</Term>
    </Tag>
  );
}

// The weights from the measured binary data points: the key numbers, the uncertainty of each gas and the table of weights.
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
      <Stats id="calibrated-score">
        <Stat label={<Term id="weight">Effective number of workflows</Term>} value={num(cal.n_effective, 3)} sub="1 / sum of squared weights" />
        <Stat
          label={<Term id="loo">Validation error</Term>}
          value={loo.some(fin) ? <span className="consensus-values">{loo.map((v, c) => <span key={c}><Chem text={names[c]} /> {fin(v) ? pct(v, 1) : "–"}</span>)}</span> : "–"}
          sub={cal.states.length > 1 ? "MAPE, each data point left out in turn" : "needs two binary data points"}
        />
        <Stat
          label="Closest workflow"
          value={cal.representative || "None"}
          sub={cal.representative ? `distance ${pct(cal.representative_distance)} to the calibrated consensus` : "no workflow covers 95% of the grid"}
        />
      </Stats>
      <div className="view-controls consensus-bar consensus-fields">
        <NumberField label={<>Uncertainty of <Chem text={names[0]} /> (%)</>} value={unc[0]} min={0} step={1} onCommit={(v) => setUnc(0, v)} width={72} />
        <NumberField label={<>Uncertainty of <Chem text={names[1]} /> (%)</>} value={unc[1]} min={0} step={1} onCommit={(v) => setUnc(1, v)} width={72} />
        <span className="consensus-actions">
          <Term id="uncertainty">Use of the uncertainty</Term>
          <button type="button" className="button" id="calibrated-surface" onClick={() => onOpenSurface("calibrated")}>Maps of the calibrated consensus</button>
        </span>
      </div>
      <p className="consensus-line" id="calibrated-note">
        The <Term id="calibrated">calibrated consensus</Term> uses only the {plural(cal.states.length, "binary data point")} at this temperature. Check it at the pressures and compositions that you will use.
      </p>
      <div className="table-wrap consensus-table">
        <table className="grid-table result-table" id="weight-table">
          <thead>
            <tr>
              <th>Workflow</th>
              <th className="consensus-model">Model</th>
              <th className="num"><Term id="weight">Weight</Term> (%)</th>
              <th className="num"><Chem text={names[0]} /> error (%)</th>
              <th className="num"><Chem text={names[1]} /> error (%)</th>
            </tr>
          </thead>
          <tbody>
            {shown.map((row) => (
              <tr key={row.workflow} className={row.workflow === wf ? "is-current" : ""} onClick={() => onWorkflow(row.workflow)}>
                <td>
                  <span className="wf-line"><RowPick id={row.workflow} /></span>
                  {/* On a narrow screen the model is below the workflow ID, and the Model column is hidden. */}
                  <span className="wf-family consensus-model-inline">{row.form}</span>
                </td>
                <td className="consensus-model">{row.form}</td>
                <td className="num">{pctValue(100 * row.weight, 1)}</td>
                <td className="num">{pctValue(row.error[0], 1)}</td>
                <td className="num">{pctValue(row.error[1], 1)}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      {rest ? <p className="consensus-line" id="weight-rest">{plural(rest, "other retained workflow")} {rest === 1 ? "has" : "have"} a weight below 0.1%.</p> : null}
    </>
  );
}

// The binary data points of a report with the consensus selectivity: the calibrated selectivity of each data point
// from the weights of the other data points, the data points with a measured selectivity and the number of these
// inside the consensus band.
function atStatesOf(r) {
  const states = r.consensus.at_states || [];
  const cal = r.calibrated;
  const held = {};
  if (cal) cal.states.forEach((s, k) => (held[s.state_id] = cal.held_out_selectivity[k]));
  const measured = states.filter((s) => fin(s.S_ref));
  const inside = measured.filter((s) => s.S_ref >= s.S_range[0] && s.S_ref <= s.S_range[1]).length;
  return { states, held, measured, inside };
}

// The table of the binary data points as CSV text: measured and consensus values, the bands and the validation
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

// The consensus selectivity and its band at the measured binary data points, with the measured selectivity. With
// calibration, the last column is the selectivity at the data point from the weights of the other data points.
function AtStates({ r, at, onSave }) {
  const cal = r.calibrated;
  const { states, held, measured, inside } = at;
  return (
    <>
      <div className="view-controls consensus-bar">
        <p className="consensus-line" id="at-states-note">
          {measured.length
            ? `The measured selectivity is inside the consensus band at ${inside} of ${measured.length} binary data points.`
            : "No binary data point has measured loadings of both gases."}
        </p>
        {onSave ? (
          <span className="consensus-actions">
            <button type="button" className="button" id="at-states-csv" onClick={() => onSave(`selectivity_at_binary_states_${r.temperature}K.csv`, atStatesCsv(r, held))}>Download table</button>
          </span>
        ) : null}
      </div>
      <div className="table-wrap consensus-table">
        <table className="grid-table result-table" id="at-states-table">
          <thead>
            <tr>
              <th className="num">P (bar)</th>
              <th className="num">y<sub>1</sub></th>
              <th className="num">Measured</th>
              <th className="num"><Term id="consensus">Consensus</Term></th>
              <th className="num"><Term id="selectivity">Band</Term></th>
              {cal ? <th className="num"><Term id="loo">Calibrated, data point left out</Term></th> : null}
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

// The line in place of the two parts that need binary data: what binary data add, and the way to get them.
function NoBinary({ r, info, across, onGo }) {
  // Another temperature of the run that has binary data points.
  const other = across ? across.reports.findIndex((t) => t.calibrated || (t.consensus.at_states || []).length) : -1;
  const action = other >= 0 ? { label: `Show ${across.temperatures[other]} K`, onClick: () => across.onIndex(other) } : onGo ? { label: "Add binary data", onClick: () => onGo("data") } : undefined;
  return (
    <Callout id="calibrated-none" tone="info" action={action}>
      <p>
        {info && info.n_states ? `No binary data point at ${r.temperature} K.` : "No binary data."}{" "}
        <Term id="addbinary">With binary data</Term>{info && info.n_states ? " at this temperature" : ""}, the page gives each retained workflow a weight and compares the consensus band with the measured selectivity.
      </p>
    </Callout>
  );
}

export default function ConsensusView({ report, across, info, names, wf, onWorkflow, onGo, gridLog, onOpenSurface, onDownloadStates, onDownloadIast, onIastDiagrams, showBand, onShowBand, screen, onScreen, onSave }) {
  const [which, setWhich] = useState("spread");
  // The IAST workflow and the pressure of the IAST part. They stay when the part closes.
  const [iastName, setIastName] = useState(null);
  const [iastPressure, setIastPressure] = useState(null);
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
  const cal = r.calibrated;
  const at = atStatesOf(r);
  const iast = iastChoice(r, iastName);
  const iastSummary = !iast.entry
    ? "No IAST workflow in this run"
    : iast.entry.n > 0
      ? `${iast.name}: ${iast.entry.inside} of ${iast.entry.n} grid points inside the band`
      : `${iast.name}, no consensus band`;
  return (
    <div className="view stack consensus-view">
      <PageHead
        title="Consensus"
        lead="How much the retained models agree, and where they differ."
        actions={<button type="button" className="button" id="consensus-surface" onClick={() => onOpenSurface("consensus")} disabled={!forms}>Maps of the consensus</button>}
      >
        <p className="consensus-caution" id="consensus-caution">
          <Term id="consensus">Agreement between models</Term> is not evidence of accuracy.
          {forms && forms < 3 ? ` Only ${plural(forms, "model")} contributed.` : ""}
          {r.workflows.includes("Wilkins_selected") ? " The Wilkins selection uses the same family of site equations and adds no weight to the consensus." : ""}
        </p>
      </PageHead>

      {forms ? null : (
        <Callout id="consensus-none" tone="warn" title="No workflow is retained, so there is no consensus." action={onGo ? { label: "Open Screening", onClick: () => onGo("screen") } : undefined}>
          <p>Change the limits or the check boxes on the Screening view.</p>
        </Callout>
      )}

      <Stats id="consensus-score">
        <Stat label="Retained workflows" value={`${nRetained} of ${r.table.length}`} sub={<><Term id="consensus">{plural(forms, "model")}</Term> in the consensus</>} />
        <Stat label={<Term id="spread">Median spread</Term>} value={sum ? pct(sum.median, 1) : "–"} sub={sum ? `largest ${pct(sum.max, 1)}` : "no spread"} />
        <Stat
          label={<Term id="representative">Representative</Term>}
          value={rep ? rep.workflow : "None"}
          sub={rep ? (
            <>
              distance {pct(rep.distance)}
              <button type="button" className="text-button" id="representative-surface" onClick={() => onOpenSurface(rep.workflow)}>Maps of this workflow</button>
            </>
          ) : forms ? "no retained workflow covers 95% of the grid" : "no retained workflow"}
        />
      </Stats>

      <div className="consensus-pair">
        <Panel
          id="consensus-spread"
          title={<Term id="spread">Spread between models</Term>}
          actions={<Segmented small label="Gas" value={which} onChange={setWhich} options={[{ value: "spread", label: "Both" }, { value: "spread_1", label: <Chem text={names[0]} /> }, { value: "spread_2", label: <Chem text={names[1]} /> }]} />}
        >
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
          {sum ? <p className="consensus-line" id="spread-note">The spread is below 5% at {pct(100 * sum.fraction_below_5, 0)} of the grid points.</p> : null}
        </Panel>
        <Panel
          id="consensus-distance"
          flush
          title="Distance to the consensus"
          actions={r.table.some((t) => t.workflow === wf) ? <button type="button" className="text-button" id="distance-surface" onClick={() => onOpenSurface(wf)}>Maps of {wf}</button> : null}
        >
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
            <p className="consensus-empty">No workflow has a distance. The distance needs a consensus surface.</p>
          )}
        </Panel>
      </div>

      <Fold id="consensus-iast" label="IAST with the band" summary={iastSummary}>
        <IastBand
          report={r}
          names={names}
          chosen={iastName}
          onChosen={setIastName}
          pressure={iastPressure}
          onPressure={setIastPressure}
          onDownload={onDownloadIast}
          onDiagrams={onIastDiagrams}
          showBand={showBand}
          onShowBand={onShowBand}
          onGo={onGo}
        />
      </Fold>

      {cal ? (
        <Fold id="consensus-calibrated" label="Calibrated with binary data" summary={`${plural(cal.states.length, "data point")}, effective number of workflows ${num(cal.n_effective, 3)}`}>
          <Calibrated cal={cal} names={names} wf={wf} onWorkflow={onWorkflow} screen={screen} onScreen={onScreen} onOpenSurface={onOpenSurface} />
        </Fold>
      ) : null}

      {at.states.length ? (
        <Fold
          id="consensus-at-states"
          label="Selectivity at the binary data points"
          summary={at.measured.length ? `Measured selectivity inside the consensus band at ${at.inside} of ${at.measured.length} data points` : `${plural(at.states.length, "data point")}, no measured selectivity`}
        >
          <AtStates r={r} at={at} onSave={onSave} />
        </Fold>
      ) : null}

      {cal || at.states.length || !forms ? null : <NoBinary r={r} info={info} across={across} onGo={onGo} />}

      <Fold id="consensus-measure" label="Points to measure" summary={states.length ? `${plural(states.length, "point")}, spread ${range(states.map((s) => s.spread), spread1)}` : "No point"}>
        {states.length ? (
          <>
            <div className="view-controls consensus-bar">
              <p className="consensus-line">The rings on the spread map show these grid points. The retained models differ most there.</p>
              <span className="consensus-actions">
                <Term id="measure">Use of the table</Term>
                <button type="button" className="button" id="suggestions-csv" onClick={onDownloadStates}>Download table</button>
              </span>
            </div>
            <div className="table-wrap consensus-table">
              <table className="grid-table result-table" id="suggestions">
                <thead>
                  <tr>
                    <th rowSpan={2} className="num">No.</th>
                    <th rowSpan={2} className="num">P (bar)</th>
                    <th rowSpan={2} className="num">y<sub>1</sub></th>
                    <th colSpan={2} className="group"><span>Fugacity (bar)</span></th>
                    <th rowSpan={2} className="num"><Term id="spread">Spread</Term> (%)</th>
                    <th colSpan={2} className="group">
                      <span><Term id="spread" note="The two values are the 16th and the 84th percentile of the model medians at the grid point.">Loading range</Term> (mol/kg)</span>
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
          <p className="consensus-line">No point. The list needs one retained workflow or more.</p>
        )}
      </Fold>

      {across ? (
        <Fold id="consensus-across" label="Across temperatures" summary={`${across.temperatures.length} temperatures, median spread ${range(across.reports.map((t) => (t.spread_summary ? t.spread_summary.median : null)), spread1) || "–"}`}>
          <p className="consensus-line" id="across-note">
            {across.n_everywhere} of {across.workflows.length} workflows <Term id="passed">pass screening at every temperature</Term>.
            {across.representative ? (
              <>
                {" "}Closest to the consensus on average:{" "}
                <button type="button" className="text-button" onClick={() => onWorkflow(across.representative)}>{across.representative}</button>
              </>
            ) : null}
          </p>
          <div className="table-wrap consensus-table">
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
        </Fold>
      ) : null}
    </div>
  );
}
