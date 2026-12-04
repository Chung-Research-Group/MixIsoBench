import { STEPS, stepOf } from "../nav.js";
import Mark from "../shared/Mark.jsx";

// The state of the Python runtime. Narrow windows show the short text.
function RuntimeStatus({ runtime, busy }) {
  const state = runtime.failed ? "failed" : busy ? "busy" : runtime.ready ? "ready" : "loading";
  const long = { failed: "Python did not load", busy: "Calculating", ready: "Python ready", loading: runtime.text }[state];
  const short = { failed: "Python failed", busy: "Calculating", ready: "Ready", loading: "Loading" }[state];
  return (
    <span className="runtime" id="runtime" role="status" data-state={state} data-mode={runtime.mode || ""}>
      <i aria-hidden="true" />
      <span className="runtime-long">{long}</span>
      <span className="runtime-short">{short}</span>
    </span>
  );
}

// The top bar: the logo (it opens the start view), the three steps, the state of Python and the Help button.
// ``done`` is { data, models }: a step is done when its work is complete (the data are loaded, a run has results).
// ``resultsView`` is the results view that step 3 opens.
export default function TopBar({ view, onGo, done, resultsView, runtime, busy, percent, install, onHelp }) {
  const step = stepOf(view);
  const target = (id) => (id === "results" ? resultsView : id);
  const progress = runtime.failed ? null : !runtime.ready ? (
    <div className="top-progress is-indeterminate" id="top-progress" role="progressbar" aria-label="Loading Python" />
  ) : busy ? (
    <div className="top-progress" id="top-progress" role="progressbar" aria-label="Calculating" aria-valuemin={0} aria-valuemax={100} aria-valuenow={percent}>
      <i style={{ width: `${percent}%` }} />
    </div>
  ) : null;
  return (
    <header className="topbar" id="topbar">
      <div className="topbar-inner">
        <a
          className="brand"
          id="home"
          href="#start"
          title="Go to the start view"
          aria-label="MixIsoBench workbench: go to the start view"
          aria-current={view === "start" ? "page" : undefined}
          onClick={(e) => {
            e.preventDefault();
            onGo("start");
          }}
        >
          <Mark size={36} />
          <span className="brand-text">
            <span className="brand-name">
              <b>Mix</b>
              <b>Iso</b>
              <span>Bench</span>
            </span>
            <span className="brand-sub">workbench</span>
          </span>
        </a>
        <nav className="steps" id="steps" aria-label="Steps">
          <ol>
            {STEPS.map((s) => {
              const on = step === s.id;
              const isDone = !!done[s.id];
              return (
                <li key={s.id} className={(on ? "is-on" : "") + (isDone ? " is-done" : "")}>
                  <button type="button" data-step={s.id} data-view={target(s.id)} aria-current={on ? "step" : undefined} onClick={() => onGo(target(s.id))}>
                    <span className="step-number" aria-hidden="true">{isDone && !on ? "✓" : s.number}</span>
                    <span className="step-label">{s.label}</span>
                    <span className="visually-hidden">{`: step ${s.number} of ${STEPS.length}${isDone ? ", done" : ""}`}</span>
                  </button>
                </li>
              );
            })}
          </ol>
        </nav>
        <span className="topbar-tools">
          <RuntimeStatus runtime={runtime} busy={busy} />
          {install ? <button type="button" className="text-button" onClick={install}>Install as app</button> : null}
          <button type="button" className="text-button" id="help-open" aria-haspopup="dialog" onClick={onHelp}>Help</button>
        </span>
      </div>
      {progress}
    </header>
  );
}
