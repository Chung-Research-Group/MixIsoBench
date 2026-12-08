import { useEffect, useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { Chem } from "../charts/MathText.jsx";
import { Callout, PageHead, Panel, Segmented, StepFooter, Tag, Term } from "../shared/ui.jsx";
import FormatsSheet, { TABLES } from "./sheets/FormatsSheet.jsx";

// Color of the isotherm at position i of n, from blue (lowest temperature) through purple to red.
const tone = (i, n) => `hsl(${Math.round(215 + (n > 1 ? (155 * i) / (n - 1) : 0)) % 360} 68% 42%)`;

// The four tables. ``short`` is the title on the page, ``title`` is the full name for a message and for a screen reader.
// ``use`` says in one line what an optional table is for.
const SLOTS = [
  { key: "pure_1", short: "Gas 1", title: "Pure-component isotherm of gas 1", label: "component_1", main: true, many: true, table: 0 },
  { key: "pure_2", short: "Gas 2", title: "Pure-component isotherm of gas 2", label: "component_2", main: true, many: true, table: 0 },
  {
    key: "states",
    short: "Binary data",
    title: "Binary data",
    table: 1,
    use: <>The page <Term id="ranking">ranks the workflows</Term> against these measured data points and <Term id="calibrated">calibrates the consensus</Term>.</>,
  },
  {
    key: "calibration",
    short: "Binary calibration",
    title: "Binary calibration",
    table: 2,
    use: <>Data points for the workflows that fit an <Term id="binary">interaction parameter</Term> to binary data.</>,
  },
];

// The tag of a table that has a file: [kind of the tag, text]. A file waits until the page can read both
// pure-component isotherms. An empty slot has no tag: it shows how to load a file.
const SLOT_TAGS = {
  loaded: ["ok", "loaded"],
  waiting: ["", "waiting"],
  error: ["out", "error"],
};

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// Notes of the AIF reader, each given once. A note that is the same at each temperature loses its temperature.
function brief(notes) {
  const tail = (note) => note.slice(note.indexOf(": ") + 2);
  const counts = new Map();
  for (const note of notes) counts.set(tail(note), (counts.get(tail(note)) || 0) + 1);
  const files = new Set(notes.map((note) => note.slice(0, note.indexOf(": ")))).size;
  return [...new Set(notes.map((note) => (counts.get(tail(note)) === files ? tail(note) : note)))];
}

// The engine names a table by its key, and a line of the table by its number: "pure_2.csv: ..." or "pure_2.csv:5: ...".
// This gives the slot of the message and the message without the name of the table.
function slotError(dataError, files) {
  for (const slot of SLOTS) {
    const found = files[slot.key] ? new RegExp(`^${slot.key}\\.csv(?::(\\d+))?: ([\\s\\S]*)$`).exec(dataError) : null;
    if (found) return { slot, text: (found[1] ? `Line ${found[1]}: ` : "") + found[2] };
  }
  return null;
}

// One table slot in a box. The file input covers the box, so a click or a dropped file goes to it.
// The box shows its state: empty (how to load a file), waiting or loaded (the file and its number of rows) or
// error (the message of the reader). A pure-component isotherm can be several files.
function Slot({ slot, value, converted, name, gas, state, wait, waitTag, error, onFile, onFormats }) {
  const [over, setOver] = useState(false);
  const text = converted || (typeof value === "string" ? value : "");
  const rows = text ? text.trim().split(/\r?\n/).length - 1 : 0;
  const detail = [name, converted ? "read from AIF" : "", rows ? plural(rows, "row") : ""].filter(Boolean).join(", ");
  const detailId = `slot-${slot.key}-detail`;
  const kinds = slot.many ? "CSV file, or one AIF file for each temperature" : "CSV or AIF file";
  const [kind, word] = SLOT_TAGS[state] || [];
  const hint = state === "waiting" && wait ? wait : value ? `Replace the table: ${kinds}` : kinds;
  return (
    <div
      className={`tslot ${slot.main ? "tslot-main" : "tslot-quiet"} is-${state}${over ? " is-over" : ""}`}
      data-slot={slot.key}
      data-state={state}
      onDragEnter={() => setOver(true)}
      onDragOver={() => setOver(true)}
      onDragLeave={(e) => !e.currentTarget.contains(e.relatedTarget) && setOver(false)}
      onDrop={() => setOver(false)}
    >
      <span className="tslot-head">
        <span className="tslot-title">
          {slot.short}
          {gas ? <>: <Chem text={gas} /></> : null}
        </span>
        {value ? (
          <span className="tslot-state" id={detailId}>
            <Tag kind={kind || undefined}>{state === "waiting" && waitTag ? waitTag : word}</Tag>
            <span className="tslot-file">{detail || "table"}</span>
            <span className="tslot-replace" aria-hidden="true">Replace</span>
          </span>
        ) : (
          <span className="tslot-pick" id={detailId}>
            {slot.main ? "Choose files or drop them here" : "Choose or drop a file"}
          </span>
        )}
      </span>
      {slot.use ? <span className="tslot-use">{slot.use}</span> : null}
      {!value && slot.main ? (
        <span className="tslot-hint">
          A CSV file with the columns <code>{TABLES[slot.table].sample.split("\n")[0].split(",").join(", ")}</code>, or one AIF file for each temperature
        </span>
      ) : null}
      {error ? (
        <span className="tslot-error">
          <span id="data-error" role="alert">{error}</span>
          <button type="button" className="text-button tslot-formats" aria-haspopup="dialog" onClick={onFormats}>Table formats</button>
        </span>
      ) : null}
      <input
        type="file"
        accept=".csv,.aif,.txt,text/csv,text/plain"
        multiple={slot.many}
        aria-label={`${slot.title}: ${kinds}`}
        aria-describedby={detailId}
        title={hint}
        onChange={async (e) => {
          const chosen = [...e.target.files];
          if (chosen.length) {
            const texts = await Promise.all(chosen.map((file) => file.text()));
            onFile(slot.key, texts.length === 1 ? texts[0] : texts, chosen.length === 1 ? chosen[0].name : `${chosen.length} files`);
          }
          e.target.value = "";
        }}
      />
      {value ? (
        <button type="button" className="tslot-remove slot-remove" aria-label={`Remove ${slot.title}`} title="Remove this table" onClick={() => onFile(slot.key, "", "")}>
          ×
        </button>
      ) : null}
    </div>
  );
}

// Step 1: the tables. The two pure-component isotherms are necessary. The binary data and the binary calibration are optional.
// After the load, the view shows a summary of the data and the charts of the pure-component isotherms.
// The model-specific inputs, the workflows and the run are in step 2 (SetupView).
export default function DataView({ files, names, onFile, onSave, examples, example, onExample, onClear, session, dataError, runtime, onGo }) {
  const info = session && session.info;
  const [choice, setChoice] = useState(example || (examples[0] ? examples[0].id : ""));
  const [axes, setAxes] = useState("lin");
  const [formats, setFormats] = useState(false);
  const notes = info && info.notes ? SLOTS.filter((slot) => (info.notes[slot.key] || []).length || (session.converted || {})[slot.key]) : [];
  const loaded = examples.find((e) => e.id === example);

  // The list of examples shows the example that is loaded.
  useEffect(() => {
    if (example) setChoice(example);
  }, [example]);

  // A file that misses the boxes must not replace the page: the browser then opens the file, and the work is lost.
  useEffect(() => {
    const guard = (event) => {
      if (event.target instanceof HTMLInputElement && event.target.type === "file") return;
      event.preventDefault();
      if (event.dataTransfer) event.dataTransfer.dropEffect = "none";
    };
    window.addEventListener("dragover", guard);
    window.addEventListener("drop", guard);
    return () => {
      window.removeEventListener("dragover", guard);
      window.removeEventListener("drop", guard);
    };
  }, []);

  // An error of one table shows in the box of that table. Each other error shows below the boxes.
  const inSlot = dataError ? slotError(dataError, files) : null;
  // An error of the model-specific inputs of step 2 closes the data. This view gives the way out.
  const hasModelInputs = !!(files.model_inputs || files.site_capacity || files.saturation);
  const removeModelInputs = () => {
    if (files.model_inputs) onFile("model_inputs", "", "");
    if (files.site_capacity) onFile("site_capacity", "", "");
    if (files.saturation) onFile("saturation", "", "");
  };

  const hasFiles = Object.values(files).some(Boolean);
  const missing = SLOTS.filter((slot) => slot.main && !files[slot.key]);
  const stateOf = (slot) => (!files[slot.key] ? "empty" : inSlot && inSlot.slot === slot ? "error" : info ? "loaded" : "waiting");
  // Why the data are not open. The session opens only when both pure-component isotherms are here and Python is ready.
  const forPython = !info && !dataError && !missing.length && !!runtime && !runtime.ready;
  const reason = info
    ? ""
    : dataError
      ? "Correct the error to go on."
      : missing.length === 2
        ? "Load both pure-component isotherms to go on."
        : missing.length === 1
          ? `Load the pure-component isotherm of ${missing[0].short.toLowerCase()} to go on.`
          : forPython && runtime.failed
            ? "Python did not load, so the page cannot read the tables."
            : forPython
              ? "Python is loading. The page reads the tables when Python is ready."
              : "The page reads the tables.";

  const slot = (each) => (
    <Slot
      key={each.key}
      slot={each}
      value={files[each.key]}
      converted={session && session.converted ? session.converted[each.key] : null}
      name={names[each.key]}
      gas={info && each.label && !/^[12]$/.test(info.labels[each.label]) ? info.labels[each.label] : ""}
      state={stateOf(each)}
      wait={reason}
      waitTag={forPython && !runtime.failed ? "waits for Python" : ""}
      error={inSlot && inSlot.slot === each ? inSlot.text : ""}
      onFile={onFile}
      onFormats={() => setFormats(true)}
    />
  );

  const calibrationPoints = info ? Object.values(info.calibration || {}).reduce((a, b) => a + b, 0) : 0;
  const oneFileOnly = !!info && !!info.isotherms && info.isotherms.some((curves) => curves.some((iso) => !iso.shared));
  const facts = info
    ? [
        info.labels.material ? ["Material", info.labels.material] : null,
        ["Gas 1", <Chem text={info.labels.component_1} />],
        ["Gas 2", <Chem text={info.labels.component_2} />],
        [
          (info.temperatures.length === 1 ? "Temperature" : "Temperatures") + (oneFileOnly ? " of both gases" : ""),
          info.temperatures.length ? `${info.temperatures.join(", ")} K` : "none",
        ],
        info.n_states ? ["Binary data", plural(info.n_states, "data point")] : null,
        calibrationPoints ? ["Binary calibration", plural(calibrationPoints, "data point")] : null,
      ].filter(Boolean)
    : [];

  return (
    <div className="view stack step-data">
      <PageHead step="Step 1 of 3" title="Data" lead="Load the pure-component isotherms of the two gases. Binary data are optional." />
      <Panel
        id="tables"
        title={<Term id="tables">Tables</Term>}
        note={<>CSV or AIF files. <Term id="units">Units</Term>: bar, mol/kg and K.</>}
        actions={
          <>
            <button type="button" className="button" id="formats-open" aria-haspopup="dialog" onClick={() => setFormats(true)}>Table formats</button>
            <button type="button" className="button" id="clear" disabled={!hasFiles} title="Remove all tables" onClick={onClear}>Clear all</button>
          </>
        }
      >
        <div className="tables-grid">
          <section className="tables-group tables-main" aria-labelledby="tables-main-title">
            <div className="tables-group-head">
              <h3 className="tables-group-title" id="tables-main-title">Pure-component isotherms</h3>
              <span className="tables-group-note">Necessary. One table for each gas.</span>
            </div>
            <div className="tables-slots">{SLOTS.filter((each) => each.main).map(slot)}</div>
          </section>
          <section className="tables-group tables-optional" aria-labelledby="tables-optional-title">
            <div className="tables-group-head">
              <h3 className="tables-group-title" id="tables-optional-title">Optional tables</h3>
            </div>
            <div className="tables-slots">{SLOTS.filter((each) => !each.main).map(slot)}</div>
          </section>
          <div className="example-row">
            <label className="example-label" htmlFor="example-choice">Example data</label>
            <span className="field example-pick">
              <select id="example-choice" value={choice} onChange={(e) => setChoice(e.target.value)}>
                {examples.map((e) => (
                  <option key={e.id} value={e.id}>{e.title}</option>
                ))}
              </select>
            </span>
            <button type="button" className="button" id="load-example" onClick={() => onExample(choice)}>Load example</button>
          </div>
        </div>
        {dataError && !inSlot ? (
          <Callout id="data-error" tone="bad" title="The page cannot open these data" action={hasModelInputs ? { label: "Remove the model-specific inputs", onClick: removeModelInputs } : undefined}>
            <p className="data-error-text">{dataError}</p>
          </Callout>
        ) : null}
      </Panel>
      {info && !info.temperatures.length ? (
        <Callout id="no-common-temperature" tone="warn" title="The two gases have no temperature in common">
          <p>A run needs one temperature or more with a pure-component isotherm of each gas.</p>
        </Callout>
      ) : null}
      {info ? (
        <Panel
          id="loaded-data"
          title="Loaded data"
          actions={info.isotherms ? <Segmented small label="Axes of the pure-component isotherms" value={axes} onChange={setAxes} options={[{ value: "lin", label: "Linear" }, { value: "log", label: "Log" }]} /> : null}
        >
          <div className="loaded-top">
            <dl className="loaded-facts" id="data-summary">
              {facts.map(([label, value]) => (
                <div key={label}>
                  <dt>{label}</dt>
                  <dd>{value}</dd>
                </div>
              ))}
            </dl>
            {loaded ? (
              <p className="loaded-source" id="example-note">
                <Term id="example" note={loaded.note}>About these data</Term>
                {loaded.source ? (
                  <>
                    {" · Source: "}
                    <a href={loaded.url} target="_blank" rel="noopener noreferrer">{loaded.source}</a>
                  </>
                ) : null}
              </p>
            ) : null}
          </div>
          {notes.length ? (
            <ul className="read-notes" id="read-notes">
              {notes.map((each) => (
                <li key={each.key}>
                  {each.short}, read from AIF{(info.notes[each.key] || []).length ? ": " + brief(info.notes[each.key]).join("; ") : ""}.{" "}
                  <button type="button" className="text-button" onClick={() => onSave(`${each.key}.csv`, session.converted[each.key])}>Save as CSV</button>
                </li>
              ))}
            </ul>
          ) : null}
          {info.isotherms ? (
            <div className="cols2" id="pure-isotherms">
              {info.isotherms.map((curves, c) => (
                <LineChart
                  key={c}
                  title={`${c ? info.labels.component_2 : info.labels.component_1}, ${curves.reduce((n, iso) => n + iso.f.length, 0)} points`}
                  xlabel="Fugacity (bar)"
                  ylabel="Loading (mol/kg)"
                  xlog={axes === "log"}
                  ylog={axes === "log"}
                  height={230}
                  legendAt="below"
                  series={curves.flatMap((iso, i) => [
                    { color: tone(i, curves.length), width: 1.1, dash: iso.shared ? undefined : "3 3", x: iso.f, y: iso.q, legend: false },
                    { label: `${iso.T} K${iso.shared ? "" : " (one file only)"}`, color: tone(i, curves.length), points: true, r: 2.3, x: iso.f, y: iso.q },
                  ])}
                />
              ))}
            </div>
          ) : null}
          {oneFileOnly ? (
            <p className="loaded-caption">
              <Term id="dashed">Dashed line</Term>: only one of the two gases has this temperature.
            </p>
          ) : null}
        </Panel>
      ) : null}
      <StepFooter next={{ id: "to-models", label: "Next: Models", disabled: !info, title: info ? undefined : reason, onClick: () => onGo("models") }}>
        <span id="data-status" role="status">{reason}</span>
      </StepFooter>
      {formats ? <FormatsSheet onSave={onSave} onClose={() => setFormats(false)} /> : null}
    </div>
  );
}
