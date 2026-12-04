import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { Chem } from "../charts/MathText.jsx";
import { COLORS } from "../charts/scales.js";
import { fin, num, pct } from "../shared/format.js";
import { Callout, PageHead, Panel, Stat, Stats, Term } from "../shared/ui.jsx";

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The binary data points of this temperature that have a measured selectivity (both loadings are measured).
const measuredPoints = (r) => (r.consensus.at_states || []).filter((s) => fin(s.S_ref));

// The data points that belong to the grid pressure P[i]: nearer than a quarter of the distance between the
// neighbours of P[i], in the logarithm of the pressure. The IAST chart and the Diagrams view use the same rule.
function atPressure(P, i, points) {
  const step = Math.abs(Math.log(P[Math.min(i + 1, P.length - 1)] / P[Math.max(i - 1, 0)])) / 4;
  return points.filter((s) => Math.abs(Math.log(s.P / P[i])) <= step);
}

// The pressure of the chart when the view opens. After a run the selected grid point is in the middle of the grid.
// If it is still there, the chart starts at the grid pressure with the most measured selectivities, then at a
// pressure of a binary data point of another temperature, then at the middle pressure. If the selected grid point
// moved (here or in the Explore section), the chart starts at its pressure.
function startPressure(r, info, pick) {
  const mid = Math.floor(r.P.length / 2);
  if (pick[0] !== mid) return pick[0];
  const measured = measuredPoints(r);
  const counts = r.P.map((_, i) => atPressure(r.P, i, measured).length);
  const most = Math.max(0, ...counts);
  if (most) return counts.indexOf(most);
  const others = ((info && info.state_pressures) || []).map((P) => ({ P }));
  const other = r.P.findIndex((_, i) => atPressure(r.P, i, others).length > 0);
  return other >= 0 ? other : mid;
}

// What the models predict and how far they are apart: the consensus selectivity with its 16 to 84% band against
// the gas composition at one total pressure, with the measured binary data points near this pressure. The line
// below the chart gives the width of the band as a number, and the caution of the method.
// The chart always shows the band, so this view does not use the band switch of the other views.
function SelectivityPart({ report, info, names, forms, pick, onPick, onGo }) {
  const r = report;
  const [pressure, setPressure] = useState(() => startPressure(r, info, pick));
  const i = Math.min(pressure, r.P.length - 1);
  const sel = r.consensus.selectivity;
  const band = r.iast ? r.iast.band_factor : null;
  const measured = measuredPoints(r);
  const here = atPressure(r.P, i, measured);
  // A choice of the pressure also moves the selected grid point, so the Explore section opens at this pressure.
  const choose = (k) => {
    setPressure(k);
    if (onPick) onPick([k, pick[1]]);
  };
  // The same symbols as in the other charts: a grey band and a black dashed line for the consensus, open green
  // circles for the measured data points.
  const series = [
    { label: "Consensus, 16–84%", color: COLORS.ink, band: true, opacity: 0.13, x: r.y1, lo: sel.low[i], hi: sel.high[i] },
    { label: "Consensus", color: COLORS.ink, dash: "5 4", width: 2, x: r.y1, y: sel.S[i] },
    ...(here.length ? [{ label: "Measured", color: COLORS.ref, points: true, x: here.map((s) => s.y1), y: here.map((s) => s.S_ref) }] : []),
  ];
  return (
    <Panel
      id="overview-chart"
      className="overview-chart"
      title={<><Term id="selectivity">Selectivity</Term> of <Chem text={names[0]} /> over <Chem text={names[1]} /></>}
      actions={
        <label className="field overview-field">
          <span>Total pressure</span>
          <select id="overview-pressure" value={i} onChange={(e) => choose(parseInt(e.target.value, 10))}>
            {r.P.map((p, k) => (
              <option key={k} value={k}>{num(p)} bar{atPressure(r.P, k, measured).length ? " (binary data points)" : ""}</option>
            ))}
          </select>
        </label>
      }
    >
      <LineChart
        xlabel={`Gas mole fraction of ${names[0]}, y1`}
        ylabel="Selectivity, (x1/x2) / (y1/y2)"
        xdomain={[0, 1]}
        ylog
        height={280}
        legendAt="below"
        empty="No consensus selectivity at this pressure"
        series={series}
      />
      <p className="overview-band" id="overview-band">
        {forms > 1 && band ? (
          <>The retained models <Term id="bandwidth">differ by a factor of {num(band.median, 3)}</Term> in selectivity (median over the grid points; the largest factor is {num(band.max, 3)}).</>
        ) : forms === 1 ? (
          <>
            Only one model is in the consensus, so the <Term id="bandwidth">band</Term> has no width.{" "}
            <button type="button" className="text-button" id="overview-more-models" onClick={() => onGo("models")}>Select workflows of more models in step 2</button>
          </>
        ) : (
          "The consensus has no band."
        )}
      </p>
      {/* The caution of the method. It is on the view once. */}
      <p className="overview-caution" id="overview-caution">Agreement between models is not evidence of accuracy.</p>
    </Panel>
  );
}

// What the binary data say about the prediction: the workflow with the smallest error, and the number of measured
// selectivities inside the consensus band. Without binary data: what binary data add, and the way to step 1.
function BinaryPart({ report, bench, forms, onGo, onOpenSurface }) {
  const r = report;
  if (!bench) {
    return (
      <Panel id="overview-binary" title="Binary data" note="none in this run">
        <p className="overview-line">
          With measured <Term id="binarydata">binary data</Term>, the page ranks the workflows by their error and calibrates the consensus.
        </p>
        <button type="button" className="text-button" id="overview-add-binary" onClick={() => onGo("data")}>Add binary data in step 1</button>
      </Panel>
    );
  }
  // The rank uses the mean APE of the two gases, as the Ranking section does at first.
  const compared = bench.ranking.filter((x) => x.in_common_group);
  const best = compared.find((x) => x.mape_rank === 1) || (compared.length === 1 ? compared[0] : null);
  const bestRow = best ? r.table.find((t) => t.workflow === best.workflow) : null;
  const points = r.consensus.at_states || [];
  const measured = measuredPoints(r);
  const inside = measured.filter((s) => s.S_ref >= s.S_range[0] && s.S_ref <= s.S_range[1]).length;
  return (
    <Panel id="overview-binary" title="Compared with the binary data">
      <ul className="overview-facts">
        <li>
          <p className="overview-line" id="overview-best">
            {best ? (
              <>
                <b>{best.workflow}</b> {best.mape_rank ? "has the smallest error" : "is the only compared workflow"}: <Term id="mape">mean APE</Term> <b>{pct(best.mape.component_mean)}</b>
                {best.mape_rank ? `, rank ${best.mape_rank} of ${plural(compared.length, "compared workflow")}.` : "."}
                {bestRow && !bestRow.retained ? " Screening excludes this workflow at this temperature." : ""}
              </>
            ) : (
              "No workflow has an error against the binary data. The Ranking section gives the reason."
            )}
          </p>
          <button type="button" className="text-button" id="overview-ranking" onClick={() => onGo("ranking")}>Open the ranking</button>
        </li>
        {/* Without a consensus there is no band, and the report has no values at the binary data points. */}
        {forms ? (
          <li>
            <p className="overview-line" id="overview-inside">
              {measured.length ? (
                <>The measured selectivity is inside the <Term id="bandwidth">consensus band</Term> at <b>{inside}&nbsp;of&nbsp;{measured.length}</b> binary data points.</>
              ) : points.length ? (
                "No binary data point has measured loadings of both gases."
              ) : (
                "No binary data point is at this temperature."
              )}
            </p>
            {r.calibrated ? (
              <button type="button" className="text-button" id="overview-calibrated" onClick={() => onOpenSurface("calibrated")}>Open the maps of the calibrated consensus</button>
            ) : null}
          </li>
        ) : null}
      </ul>
    </Panel>
  );
}

// The first view of the results: the answer in short, and the way to each detail.
//   report     the results at the selected temperature (see ConsensusView for its fields)
//   across     the results of all temperatures, or null for one temperature
//   bench      the comparison with the binary data (ranking), or null without a Binary data table
//   info       the loaded data (session.info)
//   names      the names of the two gases
//   onGo       open a view: "consensus", "screen", "ranking", "data", "models"
//   onOpenSurface   open the maps of "consensus", "calibrated" or a workflow
//   onDownloadStates   download the table of the points to measure
//   downloads  the main files of the results: [{ id, label, file, onClick }]
//   pick, onPick   the selected grid point [index of the pressure, index of the composition] and its setter.
//                  The Explore section uses the same grid point.
// The view has no table of workflows and no band switch, so it does not use wf, onWorkflow, showBand and onShowBand.
export default function OverviewView({ report, across, bench, info, names, onGo, onOpenSurface, onDownloadStates, downloads = [], pick, onPick }) {
  const r = report;
  // The numbers have the definitions of the Consensus section.
  const forms = Object.keys(r.forms).length;
  const total = r.table.length;
  const nRetained = r.table.filter((t) => t.retained).length;
  const sum = r.spread_summary;
  const rep = r.representative ? r.table.find((t) => t.workflow === r.representative) : null;
  const points = r.suggestions || [];
  const top = points[0];

  return (
    <div className="view stack overview-view">
      <PageHead
        title="Overview"
        lead={<>The prediction for a mixture of <Chem text={names[0]} /> and <Chem text={names[1]} /> at {r.temperature} K{r.measured === false ? " (from the temperature fit)" : ""}, in short.</>}
      />

      {forms ? null : (
        <Callout id="overview-none" tone="warn" title="No workflow is retained, so there is no consensus" action={{ label: "Open the screening", onClick: () => onGo("screen") }}>
          <p>Change the limits or the check boxes in the Screening section.</p>
        </Callout>
      )}

      {/* The chart on the left, the key numbers and the binary data on the right. Without a consensus there is no chart. */}
      <div className={"overview-main" + (forms ? "" : " is-single")}>
        {forms ? <SelectivityPart report={r} info={info} names={names} forms={forms} pick={pick} onPick={onPick} onGo={onGo} /> : null}
        <div className="overview-side">
          <Stats id="overview-stats">
            <Stat
              label={<Term id="screen">Retained workflows</Term>}
              value={`${nRetained} of ${total}`}
              sub={across ? `${across.n_everywhere} at every temperature` : nRetained < total ? `${total - nRetained} excluded by screening` : "none excluded"}
            />
            <Stat label={<Term id="consensus">Models in the consensus</Term>} value={forms} sub={forms > 1 ? "with equal weights" : forms ? "no band with one model" : "no consensus"} />
            <Stat label={<Term id="spread">Spread of the loadings</Term>} value={sum ? pct(sum.median, 1) : "–"} sub={sum ? `median; largest ${pct(sum.max, 1)}` : "no spread"} />
            <Stat
              label={<Term id="representative">Representative workflow</Term>}
              value={<span className="overview-name">{rep ? rep.workflow : "None"}</span>}
              sub={rep ? `distance ${pct(rep.distance)}` : forms ? "no retained workflow covers 95% of the grid" : "no retained workflow"}
            />
          </Stats>
          <BinaryPart report={r} bench={bench} forms={forms} onGo={onGo} onOpenSurface={onOpenSurface} />
        </div>
      </div>

      <Panel id="overview-next" title="Next steps">
        <div className="overview-steps">
          <div className="overview-step">
            <h3>See the loadings</h3>
            <p>The <Term id="maps">maps</Term> show the consensus loading of each gas at each pressure and composition of the grid.</p>
            <div className="overview-step-actions">
              <button type="button" className="button" id="overview-maps" disabled={!forms} onClick={() => onOpenSurface("consensus")}>Open the maps of the consensus</button>
            </div>
          </div>
          <div className="overview-step">
            <h3>Measure where the models differ most</h3>
            {top ? (
              <p>
                The spread is largest at {num(top.P)} bar and y<sub>1</sub> = {num(top.y1)}: {pct(top.spread, 1)}. The table lists {points.length === 1 ? "this point" : `${points.length} such`}{" "}
                <Term id="measure">{points.length === 1 ? "to measure" : "points to measure"}</Term>.
              </p>
            ) : (
              <p>No point. The list needs one retained workflow or more.</p>
            )}
            <div className="overview-step-actions">
              <button type="button" className="button" id="overview-points" disabled={!top} onClick={onDownloadStates}>Download the table</button>
              <button type="button" className="text-button" id="overview-points-show" onClick={() => onGo("consensus")}>Show in Consensus</button>
            </div>
          </div>
          <div className="overview-step">
            <h3>Check the screening</h3>
            <p>
              {nRetained < total
                ? `${total - nRetained} of ${plural(total, "workflow")} ${total - nRetained === 1 ? "is" : "are"} excluded. Screening gives the reason for each workflow.`
                : `${total === 1 ? "The workflow passes" : `All ${total} workflows pass`} the tests. Screening shows each test and the pure-component fits.`}
            </p>
            <div className="overview-step-actions">
              <button type="button" className="button" id="overview-screen" onClick={() => onGo("screen")}>Open the screening</button>
            </div>
          </div>
        </div>
      </Panel>

      <Panel id="overview-downloads" className="overview-downloads" title="Downloads" note={across ? "at the selected temperature" : undefined}>
        <div className="overview-files">
          {downloads.map((d) => (
            <button key={d.id} type="button" className="button" id={d.id} onClick={d.onClick}>
              {d.label}
              <span className="overview-file">{d.file}</span>
            </button>
          ))}
        </div>
      </Panel>
    </div>
  );
}
