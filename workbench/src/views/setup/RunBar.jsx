import { Callout, Term } from "../../shared/ui.jsx";

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The one primary action of step 2: the Run button, with what a run calculates, the progress of a run and the
// error of the last run. While the workflow list is open, the bar stays at the lower edge of the window (styles/run.css).
// ``runNote`` says why a run cannot start. After a run, a second button opens the results.
export default function RunBar({ selected, grid, tfit, onRun, onStop, canRun, runNote, progress, runError, hasResults, onGo }) {
  // What a run calculates: the selected workflows at each temperature of the run.
  const fitOn = tfit === "heat" || tfit === "sites";
  const others = fitOn ? grid.extra.split(/[\s,;]+/).filter(Boolean).map(Number).filter((t) => t > 0) : [];
  const nT = new Set([...grid.temps.map(parseFloat), ...others]).size;
  const plan = selected.size && nT ? `${plural(selected.size, "workflow")} at ${nT === 1 ? "1 temperature" : `each of ${nT} temperatures`}` : "";
  const running = !!progress;
  const percent = running ? Math.round(100 * progress.fraction) : 0;
  // A run that the person stopped is not a failure, so its message has no red colour.
  const stopped = /^The run was stopped/.test(runError || "");
  const blocked = runNote || (!grid.temps.length ? "Select a temperature of the run" : "");
  return (
    <section className={"run-bar" + (running ? " is-running" : "")} id="run-bar" aria-label="Run">
      {runError ? <Callout id="run-error" tone={stopped ? "info" : "bad"}>{runError}</Callout> : null}
      <div className="run-bar-card">
        <div className="run-bar-text">
          <p className={"run-bar-note" + (!running && blocked ? " is-blocked" : "")} id="run-note" aria-live="polite">
            {running ? progress.label : blocked ? blocked : plan ? <><Term id="runplan">A run</Term> calculates {plan}.</> : null}
          </p>
          {running ? (
            <div className="run-bar-progress">
              <div className="progress" role="progressbar" aria-label="Progress of the run" aria-valuemin={0} aria-valuemax={100} aria-valuenow={percent}>
                <i style={{ width: `${percent}%` }} />
              </div>
              <span className="run-bar-percent">{percent}%</span>
            </div>
          ) : null}
        </div>
        <div className="run-bar-actions">
          {hasResults && !running ? <button type="button" className="button" id="open-results" onClick={() => onGo("overview")}>Open the results</button> : null}
          {running && onStop ? <button type="button" className="button" id="stop" onClick={onStop}>Stop</button> : null}
          <button type="button" className="button primary" id="run" disabled={!canRun} onClick={onRun}>Run</button>
        </div>
      </div>
    </section>
  );
}
