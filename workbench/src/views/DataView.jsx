import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { Chem } from "../charts/MathText.jsx";
import { PageHead, Segmented, StepFooter, Tag, Term } from "../shared/ui.jsx";
import FormatsSheet, { TABLES } from "./sheets/FormatsSheet.jsx";

// Color of the isotherm at position i of n, from blue (lowest temperature) through purple to red.
const tone = (i, n) => `hsl(${Math.round(215 + (n > 1 ? (155 * i) / (n - 1) : 0)) % 360} 68% 42%)`;

const SLOTS = [
  { key: "pure_1", title: "Pure-component isotherm 1", required: true, many: true, table: 0 },
  { key: "pure_2", title: "Pure-component isotherm 2", required: true, many: true, table: 0 },
  { key: "states", title: "Binary data", table: 1 },
  { key: "calibration", title: "Binary calibration", table: 2 },
];

// The tag of each status of a table slot: [kind of the tag, text].
const SLOT_TAGS = {
  example: ["ok", "example"],
  uploaded: ["ok", "uploaded"],
  error: ["out", "error"],
  missing: ["", "required"],
  empty: ["", "optional"],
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

// A table slot in one compact box. The file input covers the box, so a click or a dropped file goes to it.
// The tag gives the status: example, uploaded, error, required (no table yet) or optional.
// While no table is loaded, each slot shows the header line of its table. The Table formats sheet shows the full layout.
// A pure-component isotherm can be several files.
function Slot({ slot, value, converted, name, error, sample, onFile }) {
  const text = converted || (typeof value === "string" ? value : "");
  const rows = text ? text.trim().split(/\r?\n/).length - 1 : 0;
  const state = error ? "error" : value ? (name === "example" ? "example" : "uploaded") : slot.required ? "missing" : "empty";
  const [kind, word] = SLOT_TAGS[state];
  const detail = [name && name !== "example" ? name : "", converted ? "read from AIF" : "", rows ? plural(rows, "row") : ""].filter(Boolean).join(", ");
  const detailId = `slot-${slot.key}-detail`;
  return (
    <div className={`slot is-${state}`} data-slot={slot.key}>
      <span className="slot-title">{slot.title}</span>
      <span className="slot-state">
        <Tag kind={kind || undefined}>{word}</Tag>
        {value ? (
          <span className="slot-file" id={detailId} title={detail}>{detail || "loaded"}</span>
        ) : (
          <span className="slot-pick" id={detailId}>Choose<span className="slot-drop"> or drop</span>{slot.many ? " files" : " a file"}</span>
        )}
      </span>
      {!value && sample ? <code className="slot-sample">{TABLES[slot.table].sample.split("\n")[0]}</code> : null}
      <input
        type="file"
        accept=".csv,.aif,.txt,text/csv,text/plain"
        multiple={slot.many}
        aria-label={`${slot.title}: ${slot.many ? "CSV file, or one AIF file for each temperature" : "CSV or AIF file"}`}
        aria-describedby={detailId}
        title={slot.many ? "CSV file, or one AIF file for each temperature" : "CSV or AIF file"}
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
        <button type="button" className="slot-remove" aria-label={`Remove ${slot.title}`} title="Remove this table" onClick={() => onFile(slot.key, "", "")}>
          ×
        </button>
      ) : null}
    </div>
  );
}

// Step 1: the tables. The two pure-component isotherms are necessary. The binary data and the binary calibration are optional.
// The model-specific inputs, the workflows and the run are in step 2 (SetupView).
export default function DataView({ files, names, onFile, onSave, examples, example, onExample, onClear, session, dataError, onGo }) {
  const info = session && session.info;
  const [choice, setChoice] = useState(examples[0].id);
  const [axes, setAxes] = useState("lin");
  const [formats, setFormats] = useState(false);
  const notes = info && info.notes ? SLOTS.filter((slot) => (info.notes[slot.key] || []).length || (session.converted || {})[slot.key]) : [];
  const loaded = examples.find((e) => e.id === example);

  // The engine names a table by its key ("pure_2.csv: ..."). The message names it as the slot does.
  const errorSlot = dataError ? SLOTS.find((slot) => files[slot.key] && dataError.startsWith(slot.key + ".csv: ")) : null;
  const errorName = errorSlot && names[errorSlot.key] && names[errorSlot.key] !== "example" ? ` (${names[errorSlot.key]})` : "";
  const errorText = errorSlot ? `${errorSlot.title}${errorName}: ${dataError.slice(errorSlot.key.length + 6)}` : dataError;
  // An error of the model-specific inputs shows in step 2, where these inputs are.
  const modelError = !!dataError && /^(Model parameters|Shared site capacity)/.test(dataError);

  return (
    <div className="view stack data-view">
      <PageHead step="Step 1 of 3" title="Data" lead="Load the pure-component isotherms of the two gases. Binary data are optional." />
      <section aria-labelledby="tables-title">
        <div className="view-controls head-row">
          <h2 className="row-title" id="tables-title"><Term id="tables">Tables</Term></h2>
          <label className="field example-field">
            <span className="visually-hidden">Example</span>
            <select id="example-choice" value={choice} onChange={(e) => setChoice(e.target.value)}>
              {examples.map((e) => (
                <option key={e.id} value={e.id}>{e.title}</option>
              ))}
            </select>
          </label>
          <button type="button" className="button" id="load-example" onClick={() => onExample(choice)}>Load example</button>
          <button type="button" className="button" id="clear" onClick={onClear}>Clear</button>
          <button type="button" className="text-button" id="formats-open" onClick={() => setFormats(true)}>Table formats</button>
        </div>
        <div className="slots">
          {SLOTS.map((slot) => (
            <Slot
              key={slot.key}
              slot={slot}
              value={files[slot.key]}
              converted={session && session.converted ? session.converted[slot.key] : null}
              name={names[slot.key]}
              error={errorSlot === slot}
              sample={!SLOTS.some((each) => files[each.key])}
              onFile={onFile}
            />
          ))}
        </div>
        {dataError && !modelError ? <p className="error" id="data-error">{errorText}</p> : null}
        {notes.length ? (
          <ul className="list-caption" id="read-notes">
            {notes.map((slot) => (
              <li key={slot.key}>
                {slot.title}, read from AIF{(info.notes[slot.key] || []).length ? ": " + brief(info.notes[slot.key]).join("; ") : ""}.{" "}
                <button type="button" className="text-button" onClick={() => onSave(`${slot.key}.csv`, session.converted[slot.key])}>Save as CSV</button>
              </li>
            ))}
          </ul>
        ) : null}
        {info || loaded ? (
          <div className="data-facts">
            {info ? (
              <p id="data-summary">
                {info.labels.material ? info.labels.material + ": " : ""}
                <Chem text={info.labels.component_1} /> (1) and <Chem text={info.labels.component_2} /> (2) at {info.temperatures.join(", ") || "no common"} K
                {info.n_states ? `, ${plural(info.n_states, "binary data point")}` : ""}
                {Object.keys(info.calibration).length ? `, ${plural(Object.values(info.calibration).reduce((a, b) => a + b, 0), "calibration data point")}` : ""}
              </p>
            ) : null}
            {loaded ? (
              <p id="example-note">
                <Term id="example">About these data</Term>
                {loaded.source ? (
                  <>
                    {" · "}
                    <a href={loaded.url} target="_blank" rel="noopener noreferrer">{loaded.source}</a>
                  </>
                ) : null}
              </p>
            ) : null}
            {info && info.isotherms ? (
              <div className="chart-tools">
                {info.isotherms.some((curves) => curves.some((iso) => !iso.shared)) ? <Term id="dashed">Dashed line</Term> : null}
                <Segmented small label="Axes of the pure-component isotherms" value={axes} onChange={setAxes} options={[{ value: "lin", label: "Linear" }, { value: "log", label: "Log" }]} />
              </div>
            ) : null}
          </div>
        ) : null}
        {info && info.isotherms ? (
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
      </section>
      <StepFooter next={{ id: "to-models", label: "Next: Models", disabled: !info, title: info ? undefined : "Load both pure-component isotherms first", onClick: () => onGo("models") }}>
        {info ? null : "Load both pure-component isotherms to go on."}
      </StepFooter>
      {formats ? <FormatsSheet onSave={onSave} onClose={() => setFormats(false)} /> : null}
    </div>
  );
}
