import { pct, screenReason, shortForm } from "../shared/format.js";
import { ModelLink, PageHead, Panel, Segmented, Tag, Term } from "../shared/ui.jsx";

const plural = (n, one, many) => (n === 1 ? one : many);

// Why the bar shows no Mean APE or no rank for the selected workflow. The counts come from the benchmark:
// a data point is "extrapolated" if the prediction uses a pure-component fugacity outside the measured range, and "unavailable"
// if the workflow gives no prediction there. Returns null if the bar shows both values.
function rankNote(nStates, ranked, nRanked) {
  if (!nStates) return <><b>Not ranked:</b> no Binary data table is loaded.</>;
  if (!ranked) return null;
  if (!ranked.in_common_group) {
    const n = ranked.n_states;
    const out = ranked.n_extrapolated;
    const none = ranked.n_unavailable;
    const outside = <Term id="outside">outside the pure-component range</Term>;
    let why;
    if (n && out === n) why = <>{n === 1 ? "the binary data point is" : `all ${n} binary data points are`} {outside}</>;
    else if (n && none === n) why = <>the workflow gives no prediction at {n === 1 ? "the binary data point" : `the ${n} binary data points`}</>;
    else if (out && none) why = <>of {n} binary data points, {out} {plural(out, "is", "are")} {outside} and {none} {plural(none, "has", "have")} no prediction</>;
    else if (out) why = <>{out} of {n} binary data points {plural(out, "is", "are")} {outside}</>;
    else if (none) why = <>{none} of {n} binary data points {plural(none, "has", "have")} no prediction</>;
    else why = "no binary data point with reference loadings has a prediction";
    return <><b>Not ranked:</b> {why}.</>;
  }
  if (!ranked.mape_rank && nRanked < 2) return <><b>Not ranked:</b> a rank needs two or more scored workflows.</>;
  return null;
}

const Chevron = ({ back }) => (
  <svg viewBox="0 0 16 16" width="16" height="16" aria-hidden="true">
    <path d={back ? "M10 3 5 8l5 5" : "M6 3l5 5-5 5"} fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round" />
  </svg>
);

// One sentence for each view of the section.
const LEAD = {
  surface: "Loadings of one workflow or of the consensus at each pressure and composition.",
  diagrams: "Composition and selectivity of one workflow, next to the consensus.",
};

// The head of the Explore section. It shows three things, in this order:
//   1. the view: Maps or Diagrams;
//   2. what the view shows: a workflow, the consensus or the calibrated consensus (``source``). The Diagrams view
//      always shows the selected workflow with the lines of the consensus, so it has no such choice;
//   3. for a workflow: which one (previous, the name with the list, next), its model and its four scores.
// ``row`` is the row of the workflow in the screening table, ``entry`` its row in the workflow list and
// ``ranked`` its row in the ranking (null without binary data).
export default function ExploreBar({ view, onGo, report, wf, onWorkflow, source, onSource, row, entry, ranked, nRanked, nStates }) {
  if (!report) return null;
  const maps = view !== "diagrams";
  // The calibrated consensus needs binary data points at this temperature. Without them the maps show the consensus.
  const shown = !maps || !onSource ? "workflow" : source === "calibrated" && !report.calibrated ? "consensus" : source || "workflow";
  const list = report.workflows;
  const step = (d) => onWorkflow(list[(list.indexOf(wf) + d + list.length) % list.length]);
  const position = list.indexOf(wf) + 1;
  const note = rankNote(nStates, ranked, nRanked);
  const nRetained = report.table.filter((t) => t.retained).length;
  const nPoints = report.calibrated ? report.calibrated.states.length : 0;
  const options = [
    { value: "workflow", label: "Workflow" },
    { value: "consensus", label: "Consensus" },
    ...(report.calibrated ? [{ value: "calibrated", label: <span>Calibrated<span className="explore-wide"> consensus</span></span> }] : []),
  ];
  return (
    <div className="explore-bar" id="explore-bar">
      <PageHead
        title="Explore"
        lead={LEAD[view] || LEAD.surface}
        actions={(
          <div className="explore-switch">
            <Segmented label="View of the Explore section" value={view} onChange={onGo} options={[{ value: "surface", label: "Maps" }, { value: "diagrams", label: "Diagrams" }]} />
          </div>
        )}
      />
      <Panel id="wf-head" className="explore-pick">
        {/* What the maps show. This one choice sets the maps, the readout, the cross-sections and the downloads. */}
        {maps && onSource ? (
          <div className="explore-source" id="explore-source">
            <span className="explore-source-label"><Term id="shown">Show</Term></span>
            <Segmented label="What the maps show" value={shown} onChange={onSource} options={options} />
          </div>
        ) : null}
        {shown === "workflow" && row ? (
          <>
            <div className="explore-main">
              {/* The selection. The name is the workflow list: the select lies on the name. */}
              <div className="explore-row">
                <div className="explore-stepper">
                  <button type="button" className="explore-step" aria-label="Previous workflow" title="Previous workflow" onClick={() => step(-1)}><Chevron back /></button>
                  <div className="explore-list">
                    <h2 className="explore-name" id="wf-name">{wf}</h2>
                    <select id="workflow" aria-label="Workflow" value={wf} onChange={(e) => onWorkflow(e.target.value)}>
                      {report.table.map((t) => (
                        <option key={t.workflow} value={t.workflow}>{t.workflow + (t.retained ? "" : " (excluded)")}</option>
                      ))}
                    </select>
                  </div>
                  <button type="button" className="explore-step" aria-label="Next workflow" title="Next workflow" onClick={() => step(1)}><Chevron /></button>
                </div>
                <span className="explore-count">{position} of {list.length}<span className="explore-wide"> workflows</span></span>
                <span className="explore-state">
                  <Tag kind={row.retained ? "ok" : "out"}><Term id="screen">{row.retained ? "retained" : "excluded"}</Term></Tag>
                  {screenReason(row) ? <span className="explore-reason" id="wf-reason">{screenReason(row)}</span> : null}
                </span>
              </div>
              {/* The model of the workflow. */}
              <p className="explore-sub">
                {entry ? <span><ModelLink origin={entry.origin}>{shortForm(entry.form)}</ModelLink>{`: ${entry.fit}`}</span> : null}
                {entry && entry.binary ? <Tag>binary-calibrated</Tag> : null}
              </p>
            </div>
            {/* The four scores of the workflow, and why a score is missing. */}
            <div className="explore-scores">
              <dl className="explore-metrics" id="wf-metrics">
                <div>
                  <dt><Term id="nrmse">Pure-component fit NRMSE</Term></dt>
                  <dd>{pct(row.nrmse_mean)}</dd>
                </div>
                <div>
                  <dt><Term id="distance">Distance to consensus</Term></dt>
                  <dd>{pct(row.distance)}</dd>
                </div>
                <div>
                  <dt><Term id="mape">Mean APE</Term></dt>
                  <dd>{ranked && ranked.in_common_group ? pct(ranked.mape.component_mean) : "–"}</dd>
                </div>
                <div>
                  <dt><Term id="ranking">Rank</Term></dt>
                  <dd>
                    {ranked && ranked.mape_rank ? ranked.mape_rank : "–"}
                    {ranked && ranked.mape_rank ? <small> of {nRanked}</small> : null}
                  </dd>
                </div>
              </dl>
              {note ? <p className="explore-note" id="rank-note">{note}</p> : null}
            </div>
          </>
        ) : shown !== "workflow" ? (
          <div className="explore-main">
            <div className="explore-row">
              <h2 className="explore-name explore-name-plain" id="explore-shown">{shown === "calibrated" ? "Calibrated consensus" : "Consensus"}</h2>
            </div>
            <p className="explore-sub">
              {shown === "calibrated" ? (
                <span><Term id="calibrated">The consensus with weights</Term> from the {nPoints} binary data {plural(nPoints, "point", "points")} at this temperature.</span>
              ) : (
                <span><Term id="consensus">The median over the models</Term> of the {nRetained} retained {plural(nRetained, "workflow", "workflows")}.</span>
              )}
            </p>
          </div>
        ) : null}
      </Panel>
    </div>
  );
}
