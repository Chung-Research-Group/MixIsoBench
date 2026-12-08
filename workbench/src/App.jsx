import { useCallback, useEffect, useMemo, useRef, useState } from "react";
import { VIEW_LABELS, isResultView, sectionOf, stepOf, viewFromHash, viewOf } from "./nav.js";
import { createEngine } from "./python/engine.js";
import { offerDesktopInstall, saveText } from "./shared/host.js";
import { Sheet } from "./shared/ui.jsx";
import ResultsGate from "./shell/ResultsGate.jsx";
import ResultsNav from "./shell/ResultsNav.jsx";
import TopBar from "./shell/TopBar.jsx";
import ConsensusView from "./views/ConsensusView.jsx";
import DataView from "./views/DataView.jsx";
import DiagramsView from "./views/DiagramsView.jsx";
import ExploreBar from "./views/ExploreBar.jsx";
import OverviewView from "./views/OverviewView.jsx";
import RankingView from "./views/RankingView.jsx";
import ScreenView from "./views/ScreenView.jsx";
import SetupView from "./views/SetupView.jsx";
import StartView from "./views/StartView.jsx";
import SurfaceView from "./views/SurfaceView.jsx";
import ConsistencySheet from "./views/sheets/ConsistencySheet.jsx";
import HelpSheet from "./views/sheets/HelpSheet.jsx";
import WilkinsSheet, { initialWilkinsInputs } from "./views/sheets/WilkinsSheet.jsx";

// This file has the state of the page and puts the parts on the page. The views are in views/, the top bar and the
// navigation of the results are in shell/, and nav.js lists the views.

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
  // The results view that step 3 opens, and the view that the Explore section opens.
  const [resultsView, setResultsView] = useState("overview");
  const [exploreView, setExploreView] = useState("surface");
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

  // The browser tab names the open view. The page keeps the last results view and the last view of the Explore section.
  useEffect(() => {
    document.title = view === "start" ? "MixIsoBench workbench" : `${VIEW_LABELS[view]}: MixIsoBench workbench`;
    if (isResultView(view)) setResultsView(view);
    if (sectionOf(view) === "explore") setExploreView(view);
  }, [view]);

  // Open a view. The names of nav.js are valid: "start", "data", "models", "overview", "consensus", "screen",
  // "ranking", "surface" and "diagrams", and the short names "results" and "explore".
  const go = useCallback((name) => {
    const id = viewOf(name) || "start";
    setView(id);
    try {
      if (window.location.hash !== "#" + id) window.history.pushState(null, "", "#" + id);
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
      .call("open", { pure_1: files.pure_1, pure_2: files.pure_2, states: files.states || null, calibration: files.calibration || null, area_ratios: ratios.every((v) => v > 0) ? ratios : null, site_capacity: files.site_capacity || null, saturation: files.saturation || null, model_inputs: modelInputs, temperature_fit: tfit || false, reference_temperature: tfit === "heat" && tref ? Number(tref) : null })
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
    // The model-specific inputs are not tables: the tables of an example stay the example.
    if (key !== "model_inputs" && key !== "site_capacity" && key !== "saturation") {
      setExample(null);
      setTref("");
    }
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
      // The selected grid point starts at a pressure of the binary data points, if the grid has one, so that the
      // Overview and the Explore section show the measured data points first.
      const atData = P.findIndex((p) => (info.state_pressures || []).some((s) => Math.abs(Math.log(p / s)) < 1e-3));
      setPick([atData >= 0 ? atData : Math.floor(P.length / 2), Math.floor(y.length / 2)]);
      setWf((previous) => (previous && order.includes(previous) ? previous : next.across.representative || next.reports[0].representative || order[0]));
      go("overview");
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
    go("models");
  };
  const row = report && wf ? report.table.find((t) => t.workflow === wf) : null;
  const entry = session && wf ? session.catalog.find((c) => c.workflow === wf) : null;
  const ranked = bench && wf ? bench.ranking.find((r) => r.workflow === wf) : null;
  const nRanked = bench ? bench.ranking.filter((r) => r.in_common_group).length : 0;
  const refs = useMemo(() => {
    if (!bench || !report) return [];
    const seen = new Map();
    for (const r of bench.rows || []) if (Math.abs(r.T_K - report.temperature) < 1e-5 && !seen.has(r.state_id)) seen.set(r.state_id, r);
    return [...seen.values()];
  }, [bench, report]);
  const screenArgs = { ...screen, overrides };
  const percent = progress ? Math.round(100 * progress.fraction) : 0;
  const hasResults = !!report;
  const done = { data: !!info, models: hasResults, results: false };
  // The view that a section of the results opens.
  const sectionTarget = (section) => (section === "explore" ? exploreView : section);
  const onOpenSurface = (target) => {
    if (target === "consensus" || target === "calibrated") setSource(target);
    else {
      setWf(target);
      setSource("workflow");
    }
    go("surface");
  };
  const onDownloadStates = () => download("binary_states_to_measure.csv", "suggestions_csv", { suggestions: report.suggestions, temperature: report.temperature });
  // The main files of the results, for the Overview view. Each view also has its own downloads.
  const downloads = report ? [
    { id: "download-all", label: "Loadings of all workflows", file: "CSV", onClick: () => download(`all_workflows_${report.temperature}K.csv`, "surfaces_csv", { temperature: report.temperature, screening: screenArgs }) },
    { id: "download-consensus", label: "Consensus loadings", file: "CSV", onClick: () => download(`surface_consensus_${report.temperature}K.csv`, "surface_csv", { workflow: null, calibrated: false, temperature: report.temperature, screening: screenArgs }) },
    { id: "download-parameters", label: "Fit parameters", file: "JSON", onClick: () => download("fit_parameters.json", "parameters_json", {}) },
  ] : [];
  const exploreBar = (
    <ExploreBar view={view} onGo={go} report={report} wf={wf} onWorkflow={setWf} source={source} onSource={setSource} row={row} entry={entry} ranked={ranked} nRanked={nRanked} nStates={info ? info.n_states : 0} />
  );

  // For scripts that test the page: add ?test to the address. The page then has window.__workbench.
  useEffect(() => {
    if (typeof window === "undefined" || !new URLSearchParams(window.location.search).has("test")) return undefined;
    window.__workbench = {
      go,
      select: (workflows) => setSelected(new Set(workflows)),
      grid: (patch) => onGrid(patch),
      example: (id) => onExample(id),
      run: () => run(),
      state: () => ({ view, ready: !!runtime.ready, busy, hasData: !!info, hasResults, selected: [...selected], temperatures: grid.temps, runError, dataError }),
      data: () => ({ session, result, bench }),
    };
    return () => {
      delete window.__workbench;
    };
  });

  return (
    <>
      <TopBar view={view} onGo={go} done={done} resultsView={resultsView} runtime={runtime} busy={busy} percent={percent} install={install} onHelp={() => setAbout(true)} />
      {runtime.failed ? (
        <div className="content alert-row">
          <div className="alert alert-error" role="alert" id="runtime-error">
            <p className="alert-title">Python did not load</p>
            <p>{runtime.detail}</p>
            <p>
              Download this file and open it in a web browser (Chrome, Edge, Firefox or Safari) with internet access. The page loads Python from <code>{config.pyodide}</code>.
            </p>
          </div>
        </div>
      ) : null}
      {isResultView(view) && report ? <ResultsNav view={view} onGo={go} target={sectionTarget} across={across} hasBinary={!!bench} /> : null}
      <main className="content" id={"view-" + view} data-step={stepOf(view) || "start"} tabIndex={-1}>
        {view === "start" ? (
          <StartView config={config} examples={config.examples} example={example} session={session} info={info} hasResults={hasResults} busy={busy} runtime={runtime} onExample={(id) => { onExample(id); go("data"); }} onGo={go} onClear={onClear} onHelp={() => setAbout(true)} onGuide={() => setGuide(true)} />
        ) : view === "data" ? (
          <DataView files={files} names={names} onFile={onFile} onSave={save} examples={config.examples} example={example} onExample={onExample} onClear={onClear} session={session} dataError={dataError} runtime={runtime} onGo={go} />
        ) : view === "models" ? (
          <SetupView
            session={session}
            dataError={dataError}
            onGo={go}
            picker={{ onGo: go, selected, onSelect: setSelected, tfit, areas, onAreas: setAreas, onWilkins: () => editWilkins(chosenWilkinsT), onClearWilkins: appliedWilkins ? () => { setSession(null); resetWilkins(); } : null, composerOptions, onCompose: runtime.ready && session ? compose : null }}
            settings={{ files, names, onFile, tfit, onTfit: setTfit, tref, onTref: setTref, grid, onGrid }}
            run={{ selected, grid, tfit, onRun: run, onStop: stopRun, canRun, runNote, progress, runError, hasResults, onGo: go }}
          />
        ) : !report ? (
          <ResultsGate runtime={runtime} busy={busy} progress={progress} percent={percent} runError={runError} dataError={dataError} info={info} onGo={go} />
        ) : view === "overview" ? (
          <OverviewView report={report} across={across} bench={bench} session={session} info={info} names={names2} wf={wf} onWorkflow={setWf} onGo={go} onOpenSurface={onOpenSurface} onDownloadStates={onDownloadStates} downloads={downloads} gridLog={gridLog} pick={pick} onPick={setPick} showBand={showBand} onShowBand={setShowBand} refs={refs} screen={screen} />
        ) : view === "screen" ? (
          <ScreenView report={report} across={across} names={names2} wf={wf} onWorkflow={setWf} onExplore={onOpenSurface} onGo={go} onDownloadParameters={() => download("fit_parameters.json", "parameters_json", {})} onGuide={() => setGuide(true)} screen={screen} onScreen={(patch) => rescreen({ ...screen, ...patch }, overrides)} overrides={overrides} onOverride={(id, on) => rescreen(screen, { ...overrides, [id]: on })} onResetOverrides={() => rescreen(screen, {})} />
        ) : view === "surface" ? (
          <>
            {exploreBar}
            <SurfaceView onGo={go} report={report} across={across} names={names2} wf={wf} source={source} onSource={setSource} pick={pick} onPick={setPick} refs={refs} gridLog={gridLog} showBand={showBand} onShowBand={setShowBand} onDownloadAll={(every) => download(`all_workflows_${every ? "all_temperatures" : report.temperature + "K"}.csv`, "surfaces_csv", { temperature: every ? null : report.temperature, screening: screenArgs })} onDownload={(every) => download(`surface_${source === "workflow" ? wf : source}_${every ? "all_temperatures" : report.temperature + "K"}.csv`, "surface_csv", { workflow: source === "workflow" ? wf : null, calibrated: source === "calibrated", temperature: every ? null : report.temperature, screening: screenArgs })} />
          </>
        ) : view === "diagrams" ? (
          <>
            {exploreBar}
            <DiagramsView onGo={go} report={report} names={names2} wf={wf} pick={pick} onPick={setPick} refs={refs} gridLog={gridLog} compare={compare} onCompare={setCompare} showBand={showBand} onShowBand={setShowBand} />
          </>
        ) : view === "consensus" ? (
          <ConsensusView
            onGo={go}
            bench={bench}
            info={info}
            report={report}
            across={across}
            onSave={save}
            names={names2}
            wf={wf}
            onWorkflow={setWf}
            gridLog={gridLog}
            screen={screen}
            onScreen={(patch) => rescreen({ ...screen, ...patch }, overrides)}
            onOpenSurface={onOpenSurface}
            onDownloadStates={onDownloadStates}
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
          <RankingView report={report} bench={bench} names={names2} wf={wf} onWorkflow={setWf} onExplore={onOpenSurface} onGo={go} onSave={save} />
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
