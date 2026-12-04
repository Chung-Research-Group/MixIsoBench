import { Fragment, useCallback, useEffect, useMemo, useRef, useState } from "react";
import { createEngine } from "./python/engine.js";
import { pct, screenReason, shortForm } from "./shared/format.js";
import { offerDesktopInstall, saveText } from "./shared/host.js";
import Mark from "./shared/Mark.jsx";
import { Empty, ModelLink, Segmented, Sheet, Tag, Term } from "./shared/ui.jsx";
import ConsensusView from "./views/ConsensusView.jsx";
import DataView from "./views/DataView.jsx";
import DiagramsView from "./views/DiagramsView.jsx";
import RankingView from "./views/RankingView.jsx";
import ScreenView from "./views/ScreenView.jsx";
import SurfaceView from "./views/SurfaceView.jsx";
import ConsistencySheet from "./views/sheets/ConsistencySheet.jsx";
import HelpSheet from "./views/sheets/HelpSheet.jsx";
import WilkinsSheet, { initialWilkinsInputs } from "./views/sheets/WilkinsSheet.jsx";

const VIEWS = [
  ["data", "Data"],
  ["screen", "Screening"],
  ["surface", "Surface"],
  ["diagrams", "Diagrams"],
  ["consensus", "Consensus"],
  ["ranking", "Ranking"],
];
// The tab bar puts a divider after the last view of the inputs. The Wilkins DSBET options open in a dialog.
const LAST_INPUT_VIEW = "data";
const viewFromHash = () => {
  const id = typeof window !== "undefined" ? window.location.hash.slice(1) : "";
  return VIEWS.some(([v]) => v === id) ? id : "data";
};

const plural = (n, one, many) => (n === 1 ? one : many);

// Why the header shows no Mean APE or no rank for the selected workflow. The counts come from the benchmark:
// a data point is "extrapolated" if the prediction uses a pure-component fugacity outside the measured range, and "unavailable"
// if the workflow gives no prediction there. Returns null if the header shows both values.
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

// The state of the Python runtime in the header. Narrow windows show the short text.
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

// The views in one row. In a narrow window the row scrolls: a fade at an edge shows that more views are there,
// and the row moves to show the open view.
function TabBar({ view, onGo, progress }) {
  const row = useRef(null);
  const [more, setMore] = useState({ left: false, right: false });
  const measure = useCallback(() => {
    const el = row.current;
    if (!el) return;
    const left = el.scrollLeft > 1;
    const right = el.scrollLeft + el.clientWidth < el.scrollWidth - 1;
    setMore((m) => (m.left === left && m.right === right ? m : { left, right }));
  }, []);
  useEffect(() => {
    const el = row.current;
    measure();
    el.addEventListener("scroll", measure, { passive: true });
    window.addEventListener("resize", measure);
    return () => {
      el.removeEventListener("scroll", measure);
      window.removeEventListener("resize", measure);
    };
  }, [measure]);
  useEffect(() => {
    const el = row.current;
    const on = el && el.querySelector("button.is-on");
    if (!on) return;
    const room = 32;
    if (on.offsetLeft - room < el.scrollLeft) el.scrollLeft = Math.max(0, on.offsetLeft - room);
    else if (on.offsetLeft + on.offsetWidth + room > el.scrollLeft + el.clientWidth) el.scrollLeft = on.offsetLeft + on.offsetWidth + room - el.clientWidth;
    measure();
  }, [view, measure]);
  return (
    <nav className="tabs-bar" aria-label="Views">
      <div className="tabs-inner" data-more-left={more.left || undefined} data-more-right={more.right || undefined}>
        <div className="tabs" id="tabs" ref={row}>
          {VIEWS.map(([id, label]) => (
            <Fragment key={id}>
              <button type="button" data-view={id} className={view === id ? "is-on" : ""} aria-current={view === id ? "page" : undefined} onClick={() => onGo(id)}>{label}</button>
              {id === LAST_INPUT_VIEW ? <span className="tabs-divider" aria-hidden="true" /> : null}
            </Fragment>
          ))}
        </div>
      </div>
      {progress}
    </nav>
  );
}

// Default temperatures: all. Default pressure range: the total pressures that both pure-component isotherms cover
// at each chosen temperature. A partial fugacity below the first pure-component data point is an extrapolation
// to low loading, and the Screening view counts it.
function gridDefaults(info, grid, wanted) {
  const all = info.temperatures.map(String);
  if (!all.length) return grid;
  let temps = all.filter((t) => (wanted || []).includes(t));
  if (!temps.length) temps = all;
  const last = (a) => a[a.length - 1];
  let lo = 0;
  let hi = Infinity;
  let widest = [Infinity, 0];
  for (const T of temps) {
    const pure = info.pure[all.indexOf(T)];
    lo = Math.max(lo, pure[0].f[0], pure[1].f[0]);
    hi = Math.min(hi, last(pure[0].f), last(pure[1].f));
    widest = [Math.min(widest[0], pure[0].f[0], pure[1].f[0]), Math.max(widest[1], last(pure[0].f), last(pure[1].f))];
  }
  if (!(hi > lo)) [lo, hi] = widest;
  return { ...grid, temps, pmin: +lo.toPrecision(3), pmax: +hi.toPrecision(3) };
}

// The listed compositions: numbers between 0 and 1, separated by commas or spaces.
export function parseCompositions(text) {
  return String(text || "").split(/[\s,;]+/).filter(Boolean).map(Number).filter((v) => v > 0 && v < 1);
}

// The grid also gets the pressures and the compositions of the binary data points, if these are few, so that the
// diagrams show the reference loadings at their pressure and composition. The compositions that the user lists
// (for example 0.15 for a flue gas) are always on the grid.
function buildGrid(grid, statePressures = [], stateCompositions = []) {
  const value = (v) => parseFloat(v);
  const count = (v) => Math.max(3, Math.min(41, Math.round(value(v)) || 3));
  const [pmin, pmax, ymin, ymax] = [grid.pmin, grid.pmax, grid.ymin, grid.ymax].map(value);
  if (!(pmin > 0 && pmax > pmin)) throw new Error("Give a positive pressure range with P max above P min.");
  if (!(ymin >= 0 && ymax <= 1 && ymax > ymin)) throw new Error("Give y1 min and y1 max between 0 and 1.");
  const np = count(grid.np);
  const ny = count(grid.ny);
  const P = Array.from({ length: np }, (_, i) => {
    const t = i / (np - 1);
    return grid.log ? Math.exp(Math.log(pmin) + t * (Math.log(pmax) - Math.log(pmin))) : pmin + t * (pmax - pmin);
  });
  const y = Array.from({ length: ny }, (_, j) => ymin + (j / (ny - 1)) * (ymax - ymin));
  const extra = statePressures.filter((p) => p > pmin && p < pmax);
  if (extra.length <= 6)
    for (const p of extra) if (P.length < 41 && !P.some((v) => Math.abs(Math.log(v / p)) < 1e-3)) P.push(p);
  P.sort((a, b) => a - b);
  const listed = parseCompositions(grid.yextra);
  const fromStates = stateCompositions.filter((v) => v >= ymin && v <= ymax);
  const wanted = [...listed, ...(fromStates.length <= 8 ? fromStates : [])];
  for (const v of wanted) if (y.length < 49 && !y.some((u) => Math.abs(u - v) < 1e-6)) y.push(v);
  y.sort((a, b) => a - b);
  return { P, y };
}

export default function App({ config }) {
  const engine = useRef(null);
  const [runtime, setRuntime] = useState({ ready: false, text: "Starting" });
  const [files, setFiles] = useState({});
  const [names, setNames] = useState({});
  const [areas, setAreas] = useState(["", ""]);
  const [session, setSession] = useState(null);
  const [dataError, setDataError] = useState("");
  const [selected, setSelected] = useState(() => new Set());
  const [grid, setGrid] = useState({ temps: [], extra: "", pmin: "", pmax: "", np: 17, log: true, ymin: 0.05, ymax: 0.95, ny: 15, yextra: "" });
  const [result, setResult] = useState(null);
  const [tIndex, setTIndex] = useState(0);
  const [bench, setBench] = useState(null);
  const [gridLog, setGridLog] = useState(true);
  // The consensus band of the selectivity charts, shown or hidden in all views.
  const [showBand, setShowBand] = useState(true);
  const [wf, setWf] = useState(null);
  const [source, setSource] = useState("workflow");
  const [pick, setPick] = useState([0, 0]);
  const [screen, setScreen] = useState({ factor: 2, floor: 1, nrmse_limit: false, uncertainty: [10, 10], gibbs_check: false, composed_votes: false });
  const [composerOptions, setComposerOptions] = useState(null);
  const [overrides, setOverrides] = useState({});
  const [view, setView] = useState(viewFromHash);
  const [progress, setProgress] = useState(null);
  const [runError, setRunError] = useState("");
  const [about, setAbout] = useState(false);
  const [guide, setGuide] = useState(false);
  const [copy, setCopy] = useState(null);
  const [install, setInstall] = useState(null);
  const [example, setExample] = useState(null);
  const [compare, setCompare] = useState([]);
  const [wilkins, setWilkins] = useState(initialWilkinsInputs);
  const [wilkinsTemperature, setWilkinsTemperature] = useState("");
  const [appliedWilkins, setAppliedWilkins] = useState(null);
  const [wilkinsOpen, setWilkinsOpen] = useState(false);
  const evaluateWilkins = useCallback((args) => engine.current.call("wilkins_guide", args), []);
  // The pure-component fit: "" (each temperature), "heat" (heat fit, with a reference temperature) or "sites" (site energies).
  const [tfit, setTfit] = useState("");
  const [tref, setTref] = useState("");

  useEffect(() => {
    const started = createEngine(config, (text) => setRuntime({ ready: false, text }));
    engine.current = started;
    started.ready
      .then((out) => setRuntime({ ready: true, text: "Ready", python: out.python, mode: out.mode }))
      .catch((err) => setRuntime({ ready: false, failed: true, text: "Python did not load", detail: err.message }));
    offerDesktopInstall((request) => setInstall(() => request));
    const onHash = () => setView(viewFromHash());
    window.addEventListener("hashchange", onHash);
    return () => window.removeEventListener("hashchange", onHash);
  }, [config]);

  // The browser tab names the open view.
  useEffect(() => {
    const label = (VIEWS.find(([id]) => id === view) || VIEWS[0])[1];
    document.title = `${label}: MixIsoBench workbench`;
  }, [view]);

  const go = useCallback((id) => {
    setView(id);
    try {
      if (window.location.hash !== "#" + id) window.history.replaceState(null, "", "#" + id);
    } catch (err) {
      /* no history in this frame */
    }
    window.scrollTo(0, 0);
  }, []);

  // The parts of the composer. They do not depend on the data.
  useEffect(() => {
    if (!runtime.ready || composerOptions) return;
    engine.current.call("composer_options", {}).then(setComposerOptions).catch(() => setComposerOptions(null));
  }, [runtime.ready, composerOptions]);

  // Make a composed workflow, add it to the list and select it. A combination that is a workflow of the library selects that workflow.
  const compose = async (parts) => {
    const entry = await engine.current.call("compose", parts);
    setSession((s) => (s && !s.catalog.some((c) => c.workflow === entry.workflow) ? { ...s, catalog: [...s.catalog, entry] } : s));
    setSelected((previous) => new Set([...previous, entry.workflow]));
    return entry;
  };

  // Open a session whenever the tables or the area ratios change.
  useEffect(() => {
    if (!runtime.ready) return undefined;
    setResult(null);
    setBench(null);
    setOverrides({});
    if (!files.pure_1 || !files.pure_2) {
      setSession(null);
      setDataError("");
      return undefined;
    }
    let live = true;
    const ratios = areas.map(parseFloat);
    let modelInputs;
    try {
      modelInputs = files.model_inputs ? JSON.parse(files.model_inputs.replace(/^\uFEFF/, "")) : null;
      if (appliedWilkins) {
        const base = modelInputs || { ...appliedWilkins, conditions: [] };
        modelInputs = { ...base, conditions: [
          ...base.conditions.filter((c) => c.workflow !== "Wilkins_selected" || !appliedWilkins.conditions.some((w) => Math.abs(w.T_K - c.T_K) <= 1e-5)),
          ...appliedWilkins.conditions,
        ] };
      }
    } catch (err) {
      setSession(null);
      setDataError(`Model parameters: ${err.message}`);
      return undefined;
    }
    engine.current
      .call("open", { pure_1: files.pure_1, pure_2: files.pure_2, states: files.states || null, calibration: files.calibration || null, area_ratios: ratios.every((v) => v > 0) ? ratios : null, site_capacity: files.site_capacity || null, model_inputs: modelInputs, temperature_fit: tfit || false, reference_temperature: tfit === "heat" && tref ? Number(tref) : null })
      .then((out) => {
        if (!live) return;
        const usable = out.catalog.filter((c) => !c.missing.length);
        const names_ = new Set(usable.map((c) => c.workflow));
        setSession(out);
        setDataError("");
        setSelected((previous) => {
          const kept = [...previous].filter((k) => names_.has(k));
          return new Set(kept.length ? kept : usable.filter((c) => c.pure_preset).map((c) => c.workflow));
        });
        setGrid((g) => gridDefaults(out.info, g, g.temps));
      })
      .catch((err) => {
        if (!live) return;
        setSession(null);
        setDataError(err.message);
      });
    return () => {
      live = false;
    };
  }, [runtime.ready, files, areas, tfit, tref, appliedWilkins]);

  const resetWilkins = () => {
    setWilkins(initialWilkinsInputs());
    setWilkinsTemperature("");
    setAppliedWilkins(null);
  };
  const onFile = (key, text, name) => {
    if (key === "pure_1" || key === "pure_2" || key === "model_inputs" || key === "calibration") resetWilkins();
    setFiles((f) => ({ ...f, [key]: text }));
    setNames((n) => ({ ...n, [key]: name }));
    setExample(null);
    setTref("");
  };
  const onExample = (id) => {
    resetWilkins();
    const chosen = config.examples.find((e) => e.id === id) || config.examples[0];
    setFiles({ ...chosen.files });
    setNames(Object.fromEntries(Object.keys(chosen.files).map((k) => [k, "example"])));
    setExample(chosen.id);
    setTfit(chosen.temperature_fit === true ? "sites" : chosen.temperature_fit || "");
    setTref("");
  };
  const onClear = () => {
    resetWilkins();
    setTfit("");
    setTref("");
    setFiles({});
    setNames({});
    setSelected(new Set());
    setExample(null);
  };
  const onGrid = (patch) => setGrid((g) => ("temps" in patch && session ? gridDefaults(session.info, g, patch.temps) : { ...g, ...patch }));

  const busy = progress !== null;
  const info = session && session.info;
  const report = result ? result.reports[Math.min(tIndex, result.reports.length - 1)] : null;
  const across = result && result.temperatures.length > 1 ? { ...result.across, temperatures: result.temperatures, reports: result.reports, index: Math.min(tIndex, result.reports.length - 1), onIndex: setTIndex } : null;
  const canRun = runtime.ready && !!info && grid.temps.length > 0 && selected.size > 0 && !busy;
  const runNote = !runtime.ready ? runtime.text : !info ? "Load both pure-component isotherms" : !info.temperatures.length ? "The pure-component files share no temperature" : !selected.size ? "Select a workflow" : "";

  const run = async () => {
    setRunError("");
    let P;
    let y;
    try {
      ({ P, y } = buildGrid(grid, info.state_pressures, info.state_compositions));
    } catch (err) {
      setRunError(err.message);
      return;
    }
    const order = session.catalog.map((c) => c.workflow).filter((k) => selected.has(k));
    const others = tfit ? grid.extra.split(/[\s,;]+/).filter(Boolean).map(Number) : [];
    if (others.some((t) => !(t > 0))) {
      setRunError("Give the other temperatures in K, with a comma between two values.");
      return;
    }
    const all = [...new Set([...grid.temps.map(parseFloat), ...others])];
    const onProgress = (stage) => (p) => setProgress({ fraction: p.total ? p.done / p.total : 0, label: p.label ? `${stage}: fitting ${p.label}` : stage });
    setProgress({ fraction: 0, label: "Starting" });
    try {
      const next = await engine.current.call("analyze", { workflows: order, temperature: all, pressures: P, y1: y, stride: 2, screening: { ...screen, overrides: {} } }, onProgress("Surfaces"));
      const scored = info.n_states ? await engine.current.call("benchmark", { workflows: order }, onProgress("Binary data")) : null;
      setOverrides({});
      setResult(next);
      setTIndex(0);
      setBench(scored);
      setGridLog(grid.log);
      setPick([Math.floor(P.length / 2), Math.floor(y.length / 2)]);
      setWf((previous) => (previous && order.includes(previous) ? previous : next.across.representative || next.reports[0].representative || order[0]));
      go("screen");
    } catch (err) {
      if (err.message === "Stopped") {
        // A stopped run leaves no analysis in Python, so the old results go too.
        setResult(null);
        setBench(null);
        setRunError("The run was stopped. Select Run to start again.");
      } else setRunError(err.message);
    }
    setProgress(null);
  };

  const stopRun = () => {
    if (engine.current && engine.current.stop) engine.current.stop();
  };

  const rescreen = async (nextScreen, nextOverrides) => {
    setScreen(nextScreen);
    setOverrides(nextOverrides);
    try {
      setResult(await engine.current.call("report", { ...nextScreen, overrides: nextOverrides }));
    } catch (err) {
      setRunError(err.message);
    }
  };

  const save = async (filename, text) => {
    const leftover = await saveText(filename, text);
    if (leftover) setCopy({ filename, text: leftover });
  };
  const download = async (filename, method, args) => {
    try {
      const out = await engine.current.call(method, args);
      await save(filename, out.text);
    } catch (err) {
      setCopy({ filename: "Request failed", text: err.message });
    }
  };

  const names2 = info ? [info.labels.component_1, info.labels.component_2] : ["1", "2"];
  const chosenWilkinsT = wilkinsTemperature || String(info?.temperatures[0] ?? "");
  const editWilkins = (t) => {
    setWilkinsTemperature(t);
    const entry = Object.entries(info?.wilkins_conditions || {}).find(([key]) => Math.abs(Number(key) - Number(t)) <= 1e-5);
    setWilkins({ ...initialWilkinsInputs(), ...entry?.[1] });
    setWilkinsOpen(true);
  };
  const applyWilkins = (parameters) => {
    const T_K = Number(chosenWilkinsT);
    const condition = { workflow: "Wilkins_selected", T_K, parameters };
    setSession(null);
    setAppliedWilkins((previous) => ({
      material: info.labels.material, components: names2,
      conditions: [...(previous?.conditions || []).filter((c) => Math.abs(c.T_K - T_K) > 1e-5), condition],
    }));
    setSelected((previous) => new Set([...previous, "Wilkins_selected"]));
    setWilkinsOpen(false);
    go("data");
  };
  const row = report && wf ? report.table.find((t) => t.workflow === wf) : null;
  const entry = session && wf ? session.catalog.find((c) => c.workflow === wf) : null;
  const ranked = bench && wf ? bench.ranking.find((r) => r.workflow === wf) : null;
  const nRanked = bench ? bench.ranking.filter((r) => r.in_common_group).length : 0;
  const stepWorkflow = (d) => {
    const list = report.workflows;
    setWf(list[(list.indexOf(wf) + d + list.length) % list.length]);
  };
  const refs = useMemo(() => {
    if (!bench || !report) return [];
    const seen = new Map();
    for (const r of bench.rows || []) if (Math.abs(r.T_K - report.temperature) < 1e-5 && !seen.has(r.state_id)) seen.set(r.state_id, r);
    return [...seen.values()];
  }, [bench, report]);
  const screenArgs = { ...screen, overrides };
  const percent = progress ? Math.round(100 * progress.fraction) : 0;
  const toData = { label: "Open the Data view", onClick: () => go("data") };
  // The results views before a run: what the page waits for, and the next step.
  const needRun = runtime.failed ? (
    <Empty tone="error" title="Python did not load">The workbench needs Python for each calculation. The message above the tabs tells you what to do.</Empty>
  ) : busy ? (
    <Empty title="Calculating" footer={<div className="progress empty-progress"><i style={{ width: `${percent}%` }} /></div>}>{progress.label}</Empty>
  ) : !runtime.ready ? (
    <Empty title="Python is loading">{runtime.text} in this browser tab. Then load two pure-component isotherms on the Data view and press Run.</Empty>
  ) : runError ? (
    <Empty tone="error" title="The last run stopped" action={toData}>{runError}</Empty>
  ) : dataError ? (
    <Empty tone="error" title="The data did not load" action={toData}>{dataError}</Empty>
  ) : !info ? (
    <Empty title="No results yet" action={toData}>Load two pure-component isotherms on the Data view, then press Run.</Empty>
  ) : (
    <Empty title="No results yet" action={toData}>The data are loaded. Select the workflows on the Data view and press Run.</Empty>
  );
  const note = row ? rankNote(info ? info.n_states : 0, ranked, nRanked) : null;
  const position = report && wf ? report.workflows.indexOf(wf) + 1 : 0;
  const barProgress = runtime.failed ? null : !runtime.ready ? (
    <div className="tabs-progress is-indeterminate" role="progressbar" aria-label="Loading Python" />
  ) : busy ? (
    <div className="tabs-progress" role="progressbar" aria-label="Calculating" aria-valuemin={0} aria-valuemax={100} aria-valuenow={percent}>
      <i style={{ width: `${percent}%` }} />
    </div>
  ) : null;

  return (
    <>
      <header className="top">
        <div className="brand-bar">
          <div className="top-inner brand-row">
            <span className="brand">
              <Mark size={40} />
              <span className="brand-text">
                <span className="brand-name">
                  <b>Mix</b>
                  <b>Iso</b>
                  <span>Bench</span>
                </span>
                <span className="brand-sub">workbench</span>
              </span>
            </span>
            <span className="brand-tools">
              <RuntimeStatus runtime={runtime} busy={busy} />
              {install ? <button type="button" className="text-button" onClick={install}>Install as app</button> : null}
              <button type="button" className="text-button" id="help-open" aria-haspopup="dialog" onClick={() => setAbout(true)}>Help</button>
            </span>
          </div>
        </div>
        {runtime.failed ? (
          <div className="top-inner alert-row">
            <div className="alert alert-error" role="alert" id="runtime-error">
              <p className="alert-title">Python did not load</p>
              <p>{runtime.detail}</p>
              <p>
                Download this file and open it in a web browser (Chrome, Edge, Firefox or Safari) with internet access. The page loads Python from <code>{config.pyodide}</code>.
              </p>
            </div>
          </div>
        ) : null}
        {row ? (
          <div className="top-inner wf-head" id="wf-head">
            <div className="wf-main">
              {/* The selection. The name is the workflow list: the select lies on the name. */}
              <div className="wf-row">
                <div className="stepper">
                  <button type="button" aria-label="Previous workflow" title="Previous workflow" onClick={() => stepWorkflow(-1)}><Chevron back /></button>
                  <div className="wf-pick">
                    <h1 className="wf-name" id="wf-name">{wf}</h1>
                    <select id="workflow" aria-label="Workflow" value={wf} onChange={(e) => setWf(e.target.value)}>
                      {report.table.map((t) => (
                        <option key={t.workflow} value={t.workflow}>{t.workflow + (t.retained ? "" : " (excluded)")}</option>
                      ))}
                    </select>
                  </div>
                  <button type="button" aria-label="Next workflow" title="Next workflow" onClick={() => stepWorkflow(1)}><Chevron /></button>
                </div>
                <span className="stepper-count">{position} of {report.workflows.length}<span className="wide-only"> workflows</span></span>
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
              {across ? (
                <div className="wf-temps" id="temperature">
                  <span className="wf-temps-label" aria-hidden="true">Temperature</span>
                  <Segmented label="Temperature" small value={across.index} onChange={setTIndex} options={across.temperatures.map((t, i) => ({ value: i, label: `${t} K${across.reports[i].measured ? "" : " (fit)"}` }))} />
                </div>
              ) : null}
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
        ) : null}
      </header>
      <TabBar view={view} onGo={go} progress={barProgress} />
      <main className="content" id={"view-" + view}>
        {view === "data" ? (
          <DataView tfit={tfit} onTfit={setTfit} tref={tref} onTref={setTref} files={files} names={names} onFile={onFile} onSave={save} examples={config.examples} example={example} onExample={onExample} onClear={onClear} areas={areas} onAreas={setAreas} session={session} dataError={dataError} selected={selected} onSelect={setSelected} grid={grid} onGrid={onGrid} onRun={run} onStop={stopRun} canRun={canRun} runNote={runNote} progress={progress} runError={runError} onWilkins={() => editWilkins(chosenWilkinsT)} onClearWilkins={appliedWilkins ? () => { setSession(null); resetWilkins(); } : null} composerOptions={composerOptions} onCompose={runtime.ready && session ? compose : null} onGuide={() => setGuide(true)} />

        ) : !report ? (
          needRun
        ) : view === "screen" ? (
          <ScreenView report={report} across={across} names={names2} wf={wf} onWorkflow={setWf} onDownloadParameters={() => download("fit_parameters.json", "parameters_json", {})} onGuide={() => setGuide(true)} screen={screen} onScreen={(patch) => rescreen({ ...screen, ...patch }, overrides)} overrides={overrides} onOverride={(id, on) => rescreen(screen, { ...overrides, [id]: on })} onResetOverrides={() => rescreen(screen, {})} />
        ) : view === "surface" ? (
          <SurfaceView report={report} across={across} names={names2} wf={wf} source={source} onSource={setSource} pick={pick} onPick={setPick} refs={refs} gridLog={gridLog} showBand={showBand} onShowBand={setShowBand} onDownloadAll={(every) => download(`all_workflows_${every ? "all_temperatures" : report.temperature + "K"}.csv`, "surfaces_csv", { temperature: every ? null : report.temperature, screening: screenArgs })} onDownload={(every) => download(`surface_${source === "workflow" ? wf : source}_${every ? "all_temperatures" : report.temperature + "K"}.csv`, "surface_csv", { workflow: source === "workflow" ? wf : null, calibrated: source === "calibrated", temperature: every ? null : report.temperature, screening: screenArgs })} />
        ) : view === "diagrams" ? (
          <DiagramsView report={report} names={names2} wf={wf} pick={pick} onPick={setPick} refs={refs} gridLog={gridLog} compare={compare} onCompare={setCompare} showBand={showBand} onShowBand={setShowBand} />
        ) : view === "consensus" ? (
          <ConsensusView
            report={report}
            across={across}
            onSave={save}
            names={names2}
            wf={wf}
            onWorkflow={setWf}
            gridLog={gridLog}
            screen={screen}
            onScreen={(patch) => rescreen({ ...screen, ...patch }, overrides)}
            onOpenSurface={(target) => {
              if (target === "consensus" || target === "calibrated") setSource(target);
              else {
                setWf(target);
                setSource("workflow");
              }
              go("surface");
            }}
            onDownloadStates={() => download("binary_states_to_measure.csv", "suggestions_csv", { suggestions: report.suggestions, temperature: report.temperature })}
            showBand={showBand}
            onShowBand={setShowBand}
            onDownloadIast={(name) => download(`iast_band_${name}_${report.temperature}K.csv`, "iast_band_csv", { workflow: name, temperature: report.temperature, screening: screenArgs })}
            onIastDiagrams={(name, i) => {
              setWf(name);
              setPick([i, pick[1]]);
              go("diagrams");
            }}
          />
        ) : (
          <RankingView report={report} bench={bench} names={names2} wf={wf} onWorkflow={setWf} onSave={save} />
        )}
      </main>
      {wilkinsOpen ? (
        <Sheet id="wilkins-sheet" title="Wilkins DSBET: fit and pairing options for Wilkins_selected" wide onClose={() => setWilkinsOpen(false)}>
          <WilkinsSheet inputs={wilkins} onChange={setWilkins} names={info ? names2 : null}
            evaluate={evaluateWilkins} runtime={runtime} onSave={save} info={info} temperature={chosenWilkinsT}
            onTemperature={editWilkins} onApply={applyWilkins} onData={() => { setWilkinsOpen(false); go("data"); }} />
        </Sheet>
      ) : null}
      {about ? <HelpSheet config={config} runtime={runtime} onClose={() => setAbout(false)} onGuide={() => { setAbout(false); setGuide(true); }} /> : null}
      {guide ? <ConsistencySheet repository={config.repository} onClose={() => setGuide(false)} /> : null}
      {copy ? (
        <Sheet title={copy.filename} onClose={() => setCopy(null)}>
          <textarea className="copy-text" readOnly aria-label={copy.filename} value={copy.text} />
          <span className="copy-row">
            <button type="button" className="button primary" onClick={() => navigator.clipboard.writeText(copy.text).then(() => setCopy((c) => c && { ...c, copied: true })).catch(() => {})}>Copy</button>
            <span className="hint" role="status">{copy.copied ? "The text is on the clipboard." : ""}</span>
          </span>
        </Sheet>
      ) : null}
    </>
  );
}
