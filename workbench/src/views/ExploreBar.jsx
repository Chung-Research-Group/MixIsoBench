import { pct, screenReason, shortForm } from "../shared/format.js";
import { ModelLink, Segmented, Tag, Term } from "../shared/ui.jsx";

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

// The head of the Explore section: the switch between the maps and the diagrams, the selected workflow
// (previous, the name with the list, next), its model and its four scores.
// ``row`` is the row of the workflow in the screening table, ``entry`` its row in the workflow list and
// ``ranked`` its row in the ranking (null without binary data).
export default function ExploreBar({ view, onGo, report, wf, onWorkflow, row, entry, ranked, nRanked, nStates }) {
  if (!row) return null;
  const list = report.workflows;
  const step = (d) => onWorkflow(list[(list.indexOf(wf) + d + list.length) % list.length]);
  const position = list.indexOf(wf) + 1;
  const note = rankNote(nStates, ranked, nRanked);
  return (
    <div className="explore-bar" id="explore-bar">
      <div className="explore-switch">
        <Segmented label="View of the Explore section" value={view} onChange={onGo} options={[{ value: "surface", label: "Maps" }, { value: "diagrams", label: "Diagrams" }]} />
      </div>
      <div className="wf-head" id="wf-head">
        <div className="wf-main">
          {/* The selection. The name is the workflow list: the select lies on the name. */}
          <div className="wf-row">
            <div className="stepper">
              <button type="button" aria-label="Previous workflow" title="Previous workflow" onClick={() => step(-1)}><Chevron back /></button>
              <div className="wf-pick">
                <h2 className="wf-name" id="wf-name">{wf}</h2>
                <select id="workflow" aria-label="Workflow" value={wf} onChange={(e) => onWorkflow(e.target.value)}>
                  {report.table.map((t) => (
                    <option key={t.workflow} value={t.workflow}>{t.workflow + (t.retained ? "" : " (excluded)")}</option>
                  ))}
                </select>
              </div>
              <button type="button" aria-label="Next workflow" title="Next workflow" onClick={() => step(1)}><Chevron /></button>
            </div>
            <span className="stepper-count">{position} of {list.length}<span className="wide-only"> workflows</span></span>
            <span className="wf-state">
              <Tag kind={row.retained ? "ok" : "out"}><Term id="screen">{row.retained ? "retained" : "excluded"}</Term></Tag>
              {screenReason(row) ? <span className="wf-reason" id="wf-reason">{screenReason(row)}</span> : null}
            </span>
          </div>
          {/* The model of the workflow. */}
          <p className="wf-sub">
            {entry ? <><ModelLink origin={entry.origin}>{shortForm(entry.form)}</ModelLink>{`: ${entry.fit}`}</> : ""}
            {entry && entry.binary ? <Tag>binary-calibrated</Tag> : null}
          </p>
        </div>
        {/* The four scores of the workflow, and why a score is missing. */}
        <div className="metrics-block">
          <dl className="metrics" id="wf-metrics">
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
          {note ? <p className="metrics-note" id="rank-note">{note}</p> : null}
        </div>
      </div>
    </div>
  );
}
