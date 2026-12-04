const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The Run button with the plan of the run, the progress and the error of the last run.
// ``plan`` is the text of what a run calculates; ``runNote`` says why a run cannot start.
export default function RunBar({ selected, grid, tfit, onRun, onStop, canRun, runNote, progress, runError }) {
  // What a run calculates: the selected workflows at each temperature of the run.
  const fitOn = tfit === "heat" || tfit === "sites";
  const others = fitOn ? grid.extra.split(/[\s,;]+/).filter(Boolean).map(Number).filter((t) => t > 0) : [];
  const nT = new Set([...grid.temps.map(parseFloat), ...others]).size;
  const plan = selected.size && nT ? `${plural(selected.size, "workflow")} at ${nT === 1 ? "1 temperature" : `each of ${nT} temperatures`}` : "";
  const percent = progress ? Math.round(100 * progress.fraction) : 0;
  return (
    <section className="run-bar" id="run-bar" aria-label="Run">
        <div className="run-row">
        <button type="button" className="button primary" id="run" disabled={!canRun} onClick={onRun}>Run</button>
        {progress && onStop ? <button type="button" className="button" id="stop" onClick={onStop}>Stop</button> : null}
        <div className="run-status">
          <p className="list-caption" id="run-note" aria-live="polite">{progress ? progress.label : runNote || plan}</p>
          {progress ? (
            <div className="run-progress">
              <div className="progress" role="progressbar" aria-label="Progress of the run" aria-valuemin={0} aria-valuemax={100} aria-valuenow={percent}>
                <i style={{ width: `${percent}%` }} />
              </div>
              <span className="run-percent">{percent}%</span>
            </div>
          ) : null}
        </div>
      </div>
      {runError ? <p className="error" id="run-error">{runError}</p> : null}
    </section>
  );
}
