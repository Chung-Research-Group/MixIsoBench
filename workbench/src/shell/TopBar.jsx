import { STEPS, stepOf } from "../nav.js";
import Mark from "../shared/Mark.jsx";

// The check mark of a step that is done.
function Check() {
  return (
    <svg className="step-check" viewBox="0 0 16 16" width="14" height="14" aria-hidden="true" focusable="false">
      <path d="M3.4 8.6l3 3 6.2-7" fill="none" stroke="currentColor" strokeWidth="2.1" strokeLinecap="round" strokeLinejoin="round" />
    </svg>
  );
}

// What a step that waits needs, for the title of its button and for a screen reader.
const WAITS_FOR = {
  models: "Load the data in step 1 first",
  results: "No results yet. Run the models in step 2 first",
};

// The state of the Python runtime: a dot and a few words. A narrow window shows the short text.
// During a run the text also gives the percent of the run.
function RuntimeStatus({ runtime, busy, percent }) {
  const state = runtime.failed ? "failed" : busy ? "busy" : runtime.ready ? "ready" : "loading";
  const long = { failed: "Python did not load", busy: "Calculating", ready: "Python ready", loading: runtime.text }[state];
  const short = { failed: "Python failed", busy: "Calculating", ready: "Ready", loading: "Loading" }[state];
  const title = {
    failed: "Python did not load. The message below the top bar tells you what to do.",
    busy: "Python calculates the run in this browser tab",
    ready: "Python is ready in this browser tab",
    loading: `${runtime.text}. The page loads Python in this browser tab.`,
  }[state];
  const amount = state === "busy" ? <b className="py-percent" aria-hidden="true">{percent}%</b> : null;
  return (
    <span className="py-status" id="runtime" role="status" title={title} data-state={state} data-mode={runtime.mode || ""}>
      <i aria-hidden="true" />
      <span className="py-long">{long}</span>
      <span className="py-short">{short}</span>
      {amount}
    </span>
  );
}

// The top bar: the logo (it opens the start view), the three steps, the state of Python and the Help button.
// ``done`` is { data, models }: a step is done when its work is complete (the data are loaded, a run has results).
// ``resultsView`` is the results view that step 3 opens.
// ``install`` is a function if the host can install the page as an application, or null.
export default function TopBar({ view, onGo, done, resultsView, runtime, busy, percent, install, onHelp }) {
  const step = stepOf(view);
  const target = (id) => (id === "results" ? resultsView : id);
  const progress = runtime.failed ? null : !runtime.ready ? (
    <div className="top-progress is-indeterminate" id="top-progress" role="progressbar" aria-label="Loading Python" />
  ) : busy ? (
    <div className="top-progress" id="top-progress" role="progressbar" aria-label="Calculating" aria-valuemin={0} aria-valuemax={100} aria-valuenow={percent} aria-valuetext={`${percent}%`}>
      <i style={{ width: `${percent}%` }} />
    </div>
  ) : null;
  // A plain click opens the start view on this page. A click with a modifier key keeps its browser function.
  const onHome = (event) => {
    if (event.button !== 0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey) return;
    event.preventDefault();
    onGo("start");
  };
  // For the keyboard: go past the top bar to the content of the view.
  const onSkip = (event) => {
    event.preventDefault();
    const main = document.querySelector("main");
    if (!main) return;
    main.setAttribute("tabindex", "-1");
    main.focus();
  };
  return (
    <header className={"topbar" + (install ? " has-install" : "")} id="topbar">
      <a className="skip-link" href="#content" onClick={onSkip}>Skip to the content</a>
      <div className="topbar-inner">
        <a className="home-link" id="home" href="#start" title="Go to the start view" aria-label="MixIsoBench workbench: go to the start view" aria-current={view === "start" ? "page" : undefined} onClick={onHome}>
          <Mark size={34} />
          <span className="home-text">
            <span className="home-name">
              <b>Mix</b>
              <b>Iso</b>
              <span>Bench</span>
            </span>
            <span className="home-sub">workbench</span>
          </span>
        </a>
        <nav className="steps" id="steps" aria-label="Steps">
          <ol>
            {STEPS.map((s, i) => {
              const on = step === s.id;
              const isDone = !!done[s.id];
              // A step waits if the step before it is not done: Models waits for the data, Results waits for a run.
              const waits = !on && !isDone && i > 0 && !done[STEPS[i - 1].id];
              const state = on ? "current" : isDone ? "done" : waits ? "wait" : "todo";
              const spoken = on ? "" : isDone ? ", done" : waits ? `. ${WAITS_FOR[s.id]}` : "";
              return (
                <li key={s.id} data-state={state} className={isDone ? "is-done" : undefined}>
                  <button type="button" data-step={s.id} data-view={target(s.id)} aria-current={on ? "step" : undefined} title={waits ? WAITS_FOR[s.id] : undefined} onClick={() => onGo(target(s.id))}>
                    <span className="step-mark" aria-hidden="true">{state === "done" ? <Check /> : s.number}</span>
                    <span className="step-label">{s.label}</span>
                    <span className="visually-hidden">{`: step ${s.number} of ${STEPS.length}${spoken}`}</span>
                  </button>
                </li>
              );
            })}
          </ol>
        </nav>
        <div className="topbar-tools">
          <RuntimeStatus runtime={runtime} busy={busy} percent={percent} />
          {install ? <button type="button" className="text-button" id="install-app" onClick={install}>Install as app</button> : null}
          <button type="button" className="text-button" id="help-open" aria-haspopup="dialog" onClick={onHelp}>Help</button>
        </div>
      </div>
      {progress}
    </header>
  );
}
