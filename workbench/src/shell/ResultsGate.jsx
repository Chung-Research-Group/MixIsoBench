// A results view before a run: what the page waits for, and one button for the next step.
// The first case that applies shows: Python failed, a run in progress, Python not ready, the data did not load,
// no data, the last run stopped, and data without a run.
//   runtime    the state of Python: { ready, failed, text }
//   busy       true during a run; ``progress`` is then { fraction, label } and ``percent`` is 0 to 100
//   runError   the message of the last run that stopped, or ""
//   dataError  the message of the tables that did not load, or ""
//   info       the loaded data (session.info), or null
//   onGo       open a view
export default function ResultsGate({ runtime, busy, progress, percent, runError, dataError, info, onGo }) {
  const toData = { label: "Go to step 1: Data", onClick: () => onGo("data") };
  const toModels = { label: "Go to step 2: Models", onClick: () => onGo("models") };
  let gate;
  if (runtime.failed)
    gate = {
      id: "python-failed",
      title: "The results need Python",
      text: "Python did not load in this browser tab. The message above tells you what to do.",
      action: { label: "Reload the page", onClick: () => window.location.reload() },
      quiet: true,
    };
  else if (busy)
    gate = {
      id: "calculating",
      title: "Calculating",
      text: "The results open here when the run ends. You can stop the run in step 2.",
      bar: { percent, label: progress ? progress.label : "" },
      action: toModels,
      quiet: true,
    };
  else if (!runtime.ready)
    gate = {
      id: "python-loading",
      title: "Python is loading",
      text: `${runtime.text} in this browser tab. You can load your data in step 1 during this time.`,
      action: toData,
    };
  else if (dataError)
    gate = { id: "data-error", tone: "bad", title: "The data did not load", detail: dataError, text: "Correct the tables in step 1.", action: toData };
  else if (!info)
    gate = {
      id: "no-data",
      title: "No results yet",
      text: "The results need two pure-component isotherms and a run. Start with the data in step 1.",
      action: toData,
    };
  else if (runError)
    // A run that the user stopped is not a failure.
    gate = /^The run was stopped/.test(runError)
      ? { id: "run-stopped", title: "The last run stopped", text: "You stopped the run. Select Run in step 2 to start again.", action: toModels }
      : { id: "run-failed", tone: "bad", title: "The last run stopped", detail: runError, text: "Change the models or the conditions in step 2, then select Run again.", action: toModels };
  else
    gate = {
      id: "no-run",
      title: "No results yet",
      text: "The data are loaded. Select the models in step 2, then select Run.",
      action: toModels,
    };
  return (
    <section className={"gate" + (gate.tone ? " gate-" + gate.tone : "")} id="results-gate" data-case={gate.id} aria-labelledby="results-gate-title" role={gate.tone === "bad" ? "alert" : undefined}>
      <h1 className="gate-title" id="results-gate-title">{gate.title}</h1>
      {gate.detail ? <p className="gate-detail">{gate.detail}</p> : null}
      {gate.bar ? (
        <div className="gate-run">
          <div className="gate-bar" aria-hidden="true"><i style={{ width: `${gate.bar.percent}%` }} /></div>
          <p className="gate-stage"><span>{gate.bar.label}</span><b>{gate.bar.percent}%</b></p>
        </div>
      ) : null}
      <p className="gate-text">{gate.text}</p>
      <button type="button" className={"button gate-action" + (gate.quiet ? "" : " primary")} id="results-gate-action" onClick={gate.action.onClick}>{gate.action.label}</button>
    </section>
  );
}
