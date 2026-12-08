import { useMemo } from "react";
import { Chem } from "../charts/MathText.jsx";
import { PageHead, Panel, Tag, Term } from "../shared/ui.jsx";
import StartHistory from "./StartHistory.jsx";

// The start view: what the page does, the examples, the way to your own data, the three steps and a short history
// of the models (StartHistory).
// The logo in the top bar opens this view.
//   examples   the bundled examples: { id, title, source, url, note, files, temperature_fit }
//   example    the id of the loaded example, or null
//   info       the loaded data (session.info), or null
//   hasResults true after a run
//   onExample  load an example (the page then opens step 1)
//   onGo       open a view: "data", "models", "overview", ...
//   onClear    remove the loaded tables
//   onHelp, onGuide   open the Help sheet and the Thermodynamic consistency sheet

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
const kelvin = (v) => String(+Number(v).toFixed(2));

// The lines of a CSV table (the header and the data rows), without the empty lines.
function tableLines(text) {
  return typeof text === "string" ? text.replace(/^﻿/, "").split(/\r?\n/).filter((line) => line.trim()) : [];
}

// The values of one column of a CSV table. The result is null if the table does not have the column.
function column(text, name) {
  const [head, ...rows] = tableLines(text);
  const at = head ? head.split(",").map((cell) => cell.trim()).indexOf(name) : -1;
  return at < 0 ? null : rows.map((row) => (row.split(",")[at] || "").trim());
}

// What an example contains, from its tables: the temperatures that the two pure-component isotherms share,
// the binary data points, a binary calibration table and the temperature fit. A fact that the tables do not give is absent.
function contents(example) {
  const files = example.files || {};
  const numbers = (text) => (column(text, "T_K") || []).map(Number).filter(Number.isFinite);
  const second = new Set(numbers(files.pure_2));
  const shared = new Set(numbers(files.pure_1).filter((t) => second.has(t))).size;
  const points = Math.max(0, tableLines(files.states).length - 1);
  const fit = example.temperature_fit;
  return [
    shared ? plural(shared, "temperature") : "",
    points ? plural(points, "binary data point") : "",
    files.calibration ? "binary calibration" : "",
    fit ? (fit === "heat" ? "heat fit" : "temperature fit") : "",
  ].filter(Boolean);
}

// The sources of the examples, each source once, with the material of its first example.
function sourcesOf(examples) {
  const seen = new Map();
  for (const e of examples) {
    if (!e.source || seen.has(e.source)) continue;
    const material = (column((e.files || {}).pure_1, "material") || [])[0] || "";
    seen.set(e.source, { text: e.source, url: e.url, material });
  }
  return [...seen.values()];
}

// The pictograms of the three steps. They are schematic drawings: the curves are not data.
// t goes from 0 to 1 along the horizontal axis and v from 0 to 1 along the vertical axis.
const px = (t) => 18 + 94 * t;
const py = (v) => 64 - 52 * v;
const at = (t, v) => `${px(t).toFixed(1)},${py(v).toFixed(1)}`;
// An isotherm that rises fast and then levels off. ``top`` is the value at t = 1.
const isotherm = (b, top) => (t) => (top * (b * t * (1 + b))) / (b * (1 + b * t));
const path = (f, from = 0, to = 1) => "M" + Array.from({ length: 25 }, (_, i) => from + ((to - from) * i) / 24).map((t) => at(t, f(t))).join(" L");
const MARKS = [0.07, 0.18, 0.32, 0.5, 0.72, 0.95];
const GASES = [isotherm(7, 0.9), isotherm(1.5, 0.48)];
// Three fits of each isotherm that differ a little at high pressure.
const FITS = [[isotherm(7, 0.9), isotherm(4.6, 0.99), isotherm(10, 0.83)], [isotherm(1.5, 0.48), isotherm(1, 0.55), isotherm(2.3, 0.43)]];
const middle = (t) => 0.74 - 0.36 * t ** 0.7;
const half = (t) => 0.06 + 0.17 * t;

function Pictogram({ children }) {
  return (
    <svg className="start-pic" viewBox="0 0 120 76" width="120" height="76" aria-hidden="true" focusable="false">
      <path className="axis" d="M12,8 V68 H114" />
      {children}
    </svg>
  );
}

// Step 1: the data points of two pure-component isotherms.
function DataPictogram() {
  return (
    <Pictogram>
      {GASES.map((f, g) => MARKS.map((t) => <circle key={g + "-" + t} className={"ring gas-" + (g + 1)} cx={px(t).toFixed(1)} cy={py(f(t)).toFixed(1)} r="3" />))}
    </Pictogram>
  );
}

// Step 2: several models fitted to the same data points.
function ModelsPictogram() {
  return (
    <Pictogram>
      {FITS.map((fits, g) => fits.map((f, k) => <path key={g + "-" + k} className={"line gas-" + (g + 1)} d={path(f, 0, 1)} />))}
      {GASES.map((f, g) => MARKS.slice(0, 4).map((t) => <circle key={g + "-" + t} className={"ring ring-small gas-" + (g + 1)} cx={px(t).toFixed(1)} cy={py(f(t)).toFixed(1)} r="2.3" />))}
    </Pictogram>
  );
}

// Step 3: the consensus line with the band of the model spread.
function ResultsPictogram() {
  const ts = Array.from({ length: 25 }, (_, i) => 0.03 + (0.97 * i) / 24);
  const band = "M" + ts.map((t) => at(t, middle(t) + half(t))).join(" L") + " L" + [...ts].reverse().map((t) => at(t, middle(t) - half(t))).join(" L") + " Z";
  return (
    <Pictogram>
      <path className="band" d={band} />
      <path className="consensus" d={path(middle, 0.03, 1)} />
    </Pictogram>
  );
}

// The loaded data, at the top of the view: what is loaded, the state of the run, the way on and the way to remove the data.
function Continue({ info, loaded, hasResults, onGo, onClear }) {
  const labels = info.labels || {};
  const temps = (info.temperatures || []).map(Number).filter(Number.isFinite);
  const range = temps.length > 1 ? `${kelvin(Math.min(...temps))} to ${kelvin(Math.max(...temps))} K` : temps.length ? `${kelvin(temps[0])} K` : "";
  const calibration = Object.values(info.calibration || {}).some((n) => Number(n) > 0);
  const facts = [
    loaded ? "Example data" : "",
    temps.length ? `${plural(temps.length, "temperature")}, ${range}` : "No shared temperature",
    info.n_states ? plural(info.n_states, "binary data point") : "No binary data",
    calibration ? "Binary calibration" : "",
  ].filter(Boolean);
  const gases = `${labels.component_1} and ${labels.component_2}`;
  return (
    <section className="callout callout-ok start-continue" id="start-continue" aria-labelledby="start-continue-title">
      <div className="callout-text">
        <h2 className="callout-title" id="start-continue-title">
          Loaded: <Chem text={labels.material ? `${labels.material}, ${gases}` : gases} />
        </h2>
        <div className="start-continue-meta">
          <ul className="start-facts">
            {facts.map((fact) => <li key={fact}>{fact}</li>)}
            <li id="start-state">{hasResults ? <Tag kind="ok">Results ready</Tag> : "No run yet"}</li>
          </ul>
          <button type="button" className="text-button" id="start-clear" onClick={onClear}>Remove these data</button>
        </div>
      </div>
      <button type="button" className="button primary start-cta" id="start-go" onClick={() => onGo(hasResults ? "overview" : "data")}>
        {hasResults ? "Open the results" : "Continue"}
      </button>
    </section>
  );
}

export default function StartView({ config, examples, example, info, hasResults, onExample, onGo, onClear, onHelp, onGuide }) {
  const list = examples || [];
  const facts = useMemo(() => new Map(list.map((e) => [e.id, contents(e)])), [list]);
  const sources = useMemo(() => sourcesOf(list), [list]);
  const loaded = info ? list.find((e) => e.id === example) : null;
  // The loaded example stays as it is: a second click opens step 1 and keeps the results of its run.
  const openExample = (id) => (loaded && loaded.id === id ? onGo("data") : onExample(id));
  // With an example on the page, the way to your own data starts with empty tables,
  // so that the tables of the example do not mix with your tables.
  const ownData = () => {
    if (example) onClear();
    onGo("data");
  };
  return (
    <div className="view stack start-view">
      <PageHead
        title="Predict mixture adsorption from two pure-component isotherms"
        lead="MixIsoBench fits many mixture models to the isotherms of your two gases, screens them, and gives the mixture loadings and the selectivity with a band that shows how much the models differ."
      />
      {info ? <Continue info={info} loaded={loaded} hasResults={hasResults} onGo={onGo} onClear={onClear} /> : null}
      <div className="cols2 start-ways">
        <Panel id="start-examples" title="Start with an example" note="A click loads the tables and opens step 1.">
          <ul className="start-examples">
            {list.map((e) => {
              const isLoaded = !!loaded && loaded.id === e.id;
              return (
                <li key={e.id}>
                  <button type="button" className={"start-example" + (isLoaded ? " is-loaded" : "")} data-example={e.id} aria-pressed={example === e.id} title={e.note || undefined} onClick={() => openExample(e.id)}>
                    <span className="start-example-title"><Chem text={e.title} /></span>
                    <span className="start-example-facts">{facts.get(e.id).map((fact, i, all) => <span key={fact}>{fact}{i < all.length - 1 ? " · " : ""}</span>)}</span>
                    {isLoaded ? <Tag kind="ok">Loaded</Tag> : null}
                    <span className="start-example-arrow" aria-hidden="true" />
                  </button>
                </li>
              );
            })}
          </ul>
          {sources.map((s) => (
            <p className="start-source" key={s.text}>
              {s.material ? `Source of the ${s.material} data: ` : "Source of the data: "}
              {s.url ? <a href={s.url} target="_blank" rel="noopener noreferrer">{s.text}</a> : s.text}
            </p>
          ))}
        </Panel>
        <Panel id="start-own" className="start-own" title="Use your own data">
          <ul className="start-needs">
            <li>
              <span><Term id="pureisotherm">Pure-component isotherm</Term> of gas 1</span>
              <Tag>required</Tag>
            </li>
            <li>
              <span>Pure-component isotherm of gas 2</span>
              <Tag>required</Tag>
            </li>
            <li>
              <span><Term id="binarydata">Binary data</Term> of the mixture</span>
              <Tag>optional</Tag>
            </li>
          </ul>
          <p className="start-format">CSV files, or AIF files for the isotherms. <Term id="units">Units</Term>: pressure in bar, loading in mol/kg, temperature in K.</p>
          <div className="start-own-go">
            <button type="button" className={"button start-cta" + (info ? "" : " primary")} id="start-data" onClick={ownData}>
              {example ? "Replace the example with my data" : info ? "Change my data" : "Load my data"}
            </button>
            <span className="start-private">Your tables stay in the browser.</span>
          </div>
        </Panel>
      </div>
      <Panel id="start-how" title="How it works" note="The same three steps are in the bar at the top of the page.">
        <ol className="start-steps">
          <li className="start-step">
            <span className="start-step-head"><span className="start-step-number" aria-hidden="true">1</span>Data</span>
            <DataPictogram />
            <p className="start-step-text">Load the pure-component isotherm of each gas.</p>
          </li>
          <li className="start-step">
            <span className="start-step-head"><span className="start-step-number" aria-hidden="true">2</span>Models</span>
            <ModelsPictogram />
            <p className="start-step-text">Start the run. The page fits the selected <Term id="workflow">workflows</Term> and <Term id="screen">screens</Term> them.</p>
          </li>
          <li className="start-step">
            <span className="start-step-head"><span className="start-step-number" aria-hidden="true">3</span>Results</span>
            <ResultsPictogram />
            <p className="start-step-text">Read the loadings and the <Term id="selectivity">selectivity</Term>: the <Term id="consensus">consensus</Term> of the retained models with the <Term id="band">band</Term> of their spread.</p>
          </li>
        </ol>
      </Panel>
      <StartHistory config={config} />
      <footer className="start-foot">
        <span>MixIsoBench {config.version}</span>
        {config.developer ? <span id="start-developer">Developed by {config.developer}</span> : null}
        <button type="button" className="text-button" id="start-help" aria-haspopup="dialog" onClick={onHelp}>Help</button>
        <button type="button" className="text-button" id="start-consistency" aria-haspopup="dialog" onClick={onGuide}>How the screening tests work</button>
        {config.repository ? <a id="start-repository" href={config.repository} target="_blank" rel="noopener noreferrer">Source code</a> : null}
      </footer>
    </div>
  );
}
