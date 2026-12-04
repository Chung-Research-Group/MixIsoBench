import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { Chem } from "../charts/MathText.jsx";
import { shortForm } from "../shared/format.js";
import { Disclosure, ModelLink, NumberField, Segmented, Switch, Tag, Term } from "../shared/ui.jsx";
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
// "A", "A and B", "A, B and C".
const list = (items) => (items.length < 3 ? items.join(" and ") : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`);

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

// One workflow of the list in two lines of the same height: the ID, then the tags, the fit (or the input that
// the workflow needs) and the year of the formulation source, as a link to the source.
function WorkflowCheck({ c, checked, sites, onToggle }) {
  const off = c.missing.length > 0;
  const activity = c.activity_label && !c.fit.toLowerCase().includes(c.activity_label.toLowerCase()) ? `; ${c.activity_label}` : "";
  const need = off ? `Needs ${c.missing.join(" and ")}` : "";
  return (
    <label className={"wf-check" + (off ? " off" : "")} title={`${c.workflow}: ${shortForm(c.form)}, ${c.fit}${activity}` + (off ? `. ${need}` : "")}>
      <input type="checkbox" checked={checked} disabled={off} onChange={(e) => onToggle([c.workflow], e.target.checked)} />
      <span className="wf-body">
        <code>{c.workflow}</code>
        <span className="wf-meta">
          {c.binary ? <Tag><Term id="binary">binary</Term></Tag> : null}
          {c.areas ? <Tag><Term id="areas">areas</Term></Tag> : null}
          {c.other ? <Tag><Term id="cli">CLI</Term></Tag> : null}
          {sites && c.temperature ? <Tag kind="rep"><Term id="purefit">ΔU</Term></Tag> : null}
          <span className={off ? "wf-need" : "wf-fit"}>{off ? need : c.fit + activity}</span>
          {c.origin && c.origin.url ? (
            <ModelLink origin={c.origin} label={`Formulation source for ${c.workflow}`}>{c.origin.year ? `${c.origin.year} ↗` : null}</ModelLink>
          ) : null}
        </span>
      </span>
    </label>
  );
}

// The composer: a mixture model, a pure-component isotherm for each gas and a fitting procedure make one workflow. A combination that is a
// workflow of the library selects that workflow. A new combination joins the list under Composed workflows.
function Composer({ options, onCompose, names }) {
  const [rule, setRule] = useState("IAST");
  const [pure, setPure] = useState(["DSL", "L"]);
  const [fit, setFit] = useState("free");
  const [note, setNote] = useState(null);
  if (!options) return null;
  const spec = options.rules.find((r) => r.key === rule) || options.rules[0];
  const label = (list, key) => (list.find((x) => x.key === key) || { label: key }).label;
  const pick = (next) => {
    const r = options.rules.find((x) => x.key === next);
    setRule(next);
    setPure((p) => p.map((v) => (r.pure.includes(v) ? v : r.pure[0])));
    setFit((f) => (r.fits.includes(f) ? f : r.fits[0]));
    setNote(null);
  };
  const add = async () => {
    try {
      const entry = await onCompose({ rule, pure_1: pure[0], pure_2: pure[1], fit });
      setNote({ ok: true, text: entry.registered ? `This combination is the library workflow ${entry.workflow}. It is selected.` : `${entry.workflow} is in the list under Composed workflows and is selected.` });
    } catch (err) {
      setNote({ ok: false, text: err.message });
    }
  };
  return (
    <div className="composer" id="composer">
      <div className="view-controls">
        <label className="field">
          <span><Term id="composer">Mixture model</Term></span>
          <select id="composer-rule" value={rule} onChange={(e) => pick(e.target.value)}>
            {options.rules.map((r) => <option key={r.key} value={r.key}>{r.label}</option>)}
          </select>
        </label>
        {[0, 1].map((g) => (
          <label className="field" key={g}>
            <span>Pure-component isotherm, <Chem text={names[g]} /></span>
            <select id={`composer-pure-${g + 1}`} value={pure[g]} disabled={spec.pure.length < 2} onChange={(e) => { setPure((p) => p.map((v, i) => (i === g ? e.target.value : v))); setNote(null); }}>
              {spec.pure.map((k) => <option key={k} value={k}>{label(options.pure, k)}</option>)}
            </select>
          </label>
        ))}
        <label className="field">
          <span>Fitting procedure</span>
          <select id="composer-fit" value={fit} disabled={spec.fits.length < 2} onChange={(e) => { setFit(e.target.value); setNote(null); }}>
            {spec.fits.map((k) => <option key={k} value={k}>{label(options.fits, k)}</option>)}
          </select>
        </label>
        <button type="button" className="button" id="composer-add" onClick={add}>Add and select</button>
      </div>
      {note ? <p className={note.ok ? "list-caption" : "error"} id="composer-note" aria-live="polite">{note.text}</p> : null}
    </div>
  );
}

export default function DataView({ tfit, onTfit, tref, onTref, files, names, onFile, onSave, examples, example, onExample, onClear, areas, onAreas, session, dataError, selected, onSelect, grid, onGrid, onRun, onStop, canRun, runNote, progress, runError, onWilkins, onClearWilkins, composerOptions, onCompose, onGuide }) {
  const info = session && session.info;
  const [choice, setChoice] = useState(examples[0].id);
  const [axes, setAxes] = useState("lin");
  const [formats, setFormats] = useState(false);
  const [query, setQuery] = useState("");
  const notes = info && info.notes ? SLOTS.filter((slot) => (info.notes[slot.key] || []).length || (session.converted || {})[slot.key]) : [];
  const loaded = examples.find((e) => e.id === example);
  const catalog = session ? session.catalog : [];

  // The families in the order of the engine (the order of their first model; the control is last).
  const familyOf = (c) => (c.control ? "Control" : c.composed ? "Composed workflows" : c.family);
  const families = new Map();
  for (const c of catalog) {
    if (!families.has(familyOf(c))) families.set(familyOf(c), []);
    families.get(familyOf(c)).push(c);
  }
  const usable = catalog.filter((c) => !c.missing.length);
  const preset = (kind) => onSelect(new Set(kind === "none" ? [] : usable.filter((c) => kind === "all" || c.pure_preset).map((c) => c.workflow)));
  const toggle = (ids, on) => {
    const next = new Set(selected);
    for (const id of ids) (on ? next.add(id) : next.delete(id));
    onSelect(next);
  };
  // The filter keeps the workflows whose ID, model, fit or family contains each word of the query.
  const words = query.toLowerCase().split(/\s+/).filter(Boolean);
  const matches = (c) => {
    const text = [c.workflow, c.form, c.fit, c.activity_label, familyOf(c)].join(" ").toLowerCase();
    return words.every((w) => text.includes(w));
  };
  const shown = [...families].map(([family, items]) => [family, items, items.filter(matches)]).filter(([, , items]) => items.length);
  const nShown = shown.reduce((n, [, , items]) => n + items.length, 0);
  // The area ratios go below the family of the workflows that need them, or below the list.
  const areasFamily = ([...families].find(([, items]) => items.some((c) => c.areas)) || [null])[0];

  // The engine names a table by its key ("pure_2.csv: ..."). The message names it as the slot does.
  const errorSlot = dataError ? SLOTS.find((slot) => files[slot.key] && dataError.startsWith(slot.key + ".csv: ")) : null;
  const errorName = errorSlot && names[errorSlot.key] && names[errorSlot.key] !== "example" ? ` (${names[errorSlot.key]})` : "";
  const errorText = errorSlot ? `${errorSlot.title}${errorName}: ${dataError.slice(errorSlot.key.length + 6)}` : dataError;

  // Inputs that some workflows need in addition to the tables.
  const waiting = (input) => catalog.filter((c) => c.missing.includes(input)).map((c) => c.workflow);
  const needCapacity = waiting("a shared site capacity");
  const needParameters = waiting("temperature-specific model parameters");
  const modelError = !!dataError && /^(Model parameters|Shared site capacity)/.test(dataError);
  const given = [files.site_capacity ? `site capacity ${files.site_capacity} mol/kg` : "", files.model_inputs ? `parameters from ${names.model_inputs || "a file"}` : ""].filter(Boolean);
  const nWaiting = needCapacity.length + needParameters.length;
  const modelSummary = modelError ? "Error, see the message below" : (given.length ? given.join(", ") : "None given") + (nWaiting ? `; ${plural(nWaiting, "workflow")} need${nWaiting === 1 ? "s" : ""} them` : "");

  // The temperature fit needs two temperatures or more for each gas. A fit that is on can always go off.
  const fitOn = tfit === "heat" || tfit === "sites";
  const oneT = !!(info && info.isotherms && info.isotherms.some((curves) => curves.length < 2));
  const temps = info ? info.temperatures.map(String) : [];
  const gridT = temps.length ? (
    <div className="field">
      <span id="grid-T-label">T (K)</span>
      <div className="temp-chips" id="grid-T" role="group" aria-labelledby="grid-T-label">
        {temps.map((t) => {
          const on = grid.temps.includes(t);
          const last = on && grid.temps.length === 1;
          return (
            <button key={t} type="button" className={on ? "is-on" : ""} aria-pressed={on} title={last ? "A run needs one temperature or more" : undefined} onClick={() => (last ? null : onGrid({ temps: on ? grid.temps.filter((v) => v !== t) : [...grid.temps, t] }))}>{t}</button>
          );
        })}
      </div>
    </div>
  ) : null;
  const range = grid.pmin !== "" && grid.pmax !== "" ? `, ${grid.pmin} to ${grid.pmax} bar` : "";
  const gridSummary = `${grid.np} pressures${range}, ${grid.log ? "log" : "linear"}; ${grid.ny} compositions, y1 ${grid.ymin} to ${grid.ymax}${grid.yextra ? `, also ${grid.yextra}` : ""}`;
  // What a run calculates: the selected workflows at each temperature of the run.
  const others = fitOn ? grid.extra.split(/[\s,;]+/).filter(Boolean).map(Number).filter((t) => t > 0) : [];
  const nT = new Set([...grid.temps.map(parseFloat), ...others]).size;
  const plan = selected.size && nT ? `${plural(selected.size, "workflow")} at ${nT === 1 ? "1 temperature" : `each of ${nT} temperatures`}` : "";
  const percent = progress ? Math.round(100 * progress.fraction) : 0;

  const areaRow = (
    <div className="view-controls" id="needs">
      <span className="hint"><Term id="areas">Area ratios</Term> for the workflows with the tag areas</span>
      <NumberField label={<Chem text={`R1, ${info ? info.labels.component_1 : "gas 1"}`} />} value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
      <NumberField label={<Chem text={`R2, ${info ? info.labels.component_2 : "gas 2"}`} />} value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
      <button type="button" className="button" id="equal-areas" onClick={() => onAreas(["1", "1"])}>1 and 1</button>
    </div>
  );

  return (
    <div className="view stack data-view">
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
        {/* The start text: shown until a table is loaded. */}
        {!SLOTS.some((slot) => files[slot.key]) ? (
          <p className="list-caption" id="start-note">
            Screening uses the pure-component isotherms only. The stability test excludes a workflow whose calculation fails, that gives no value at any grid point or whose Jacobian matrix has a negative eigenvalue. The optional symmetry test also excludes a workflow whose Jacobian matrix does not have the symmetry that the Gibbs adsorption equation requires.
            {onGuide ? <>{" "}<button type="button" className="text-button" id="start-consistency" aria-haspopup="dialog" onClick={onGuide}>How the tests work</button></> : null}
          </p>
        ) : null}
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
        <Disclosure id="model-inputs" label="Model-specific inputs" summary={modelSummary}>
          <div className="view-controls">
            <NumberField label="CAMT site capacity (mol/kg)" min={0} value={files.site_capacity || ""} onCommit={(v) => onFile("site_capacity", v, "")} width={120} />
            <div className="field">
              <span id="model-json-label">Model parameters (JSON)</span>
              <span className="file-row">
                <label className="button file-button">
                  {files.model_inputs ? "Replace file" : "Choose file"}
                  <input type="file" className="visually-hidden" accept=".json,application/json" aria-labelledby="model-json-label" onChange={async (e) => {
                    const file = e.target.files[0];
                    e.target.value = "";
                    if (file) onFile("model_inputs", await file.text(), file.name);
                  }} />
                </label>
                {files.model_inputs ? (
                  <>
                    <span className="file-name" title={names.model_inputs}>{names.model_inputs}</span>
                    <button type="button" className="text-button" onClick={() => onFile("model_inputs", "", "")}>Remove</button>
                  </>
                ) : null}
              </span>
            </div>
            <span className="hint"><Term id="modelinputs">About these inputs</Term></span>
          </div>
          {nWaiting ? (
            <p className="list-caption" id="model-needs">
              {needCapacity.length ? `${list(needCapacity)} need${needCapacity.length === 1 ? "s" : ""} the site capacity. ` : ""}
              {needParameters.length ? `${list(needParameters)} need${needParameters.length === 1 ? "s" : ""} temperature-specific model parameters.` : ""}
            </p>
          ) : null}
        </Disclosure>
        {dataError ? <p className="error" id="data-error">{errorText}</p> : null}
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

      {catalog.length ? (
        <section aria-labelledby="workflows-title">
          <div className="view-controls head-row">
            <h2 className="row-title" id="workflows-title"><Term id="workflow">Workflows</Term></h2>
            <button type="button" className="button" id="preset-pure" onClick={() => preset("pure")}>Pure-component data</button>
            <button type="button" className="button" id="preset-all" onClick={() => preset("all")}>All</button>
            <button type="button" className="button" id="preset-none" onClick={() => preset("none")}>None</button>
            <span className="hint"><Term id="presets">About these buttons</Term></span>
            <button type="button" className="text-button" id="configure-wilkins" onClick={onWilkins}>Wilkins fit and pairing options</button>
          </div>
          {Object.keys(info.wilkins_conditions || {}).length > 0 && <p className="list-caption">
            Wilkins fit and pairing choices recorded at {Object.keys(info.wilkins_conditions).map(Number).sort((a, b) => a - b).join(", ")} K.{" "}
            {onClearWilkins && <button type="button" className="text-button" id="clear-wilkins" onClick={onClearWilkins}>Clear choices entered here</button>}
          </p>}
          <Disclosure
            id="workflows"
            label="List"
            summary={<><span id="wf-count">{selected.size} selected</span> of {catalog.length}{usable.length < catalog.length ? `, ${catalog.length - usable.length} not available` : ""}</>}
          >
            <div className="wf-tools">
              <label className="wf-filter">
                <span className="visually-hidden">Filter the workflows</span>
                <input type="search" id="wf-filter" value={query} placeholder="Filter by ID, model or family" autoComplete="off" spellCheck={false} onChange={(e) => setQuery(e.target.value)} onKeyDown={(e) => e.key === "Escape" && setQuery("")} />
              </label>
              {words.length ? (
                <span className="list-caption" id="wf-shown" aria-live="polite">{nShown} of {catalog.length} shown</span>
              ) : null}
              <span className="hint"><Term id="unavailable">Greyed workflows</Term></span>
            </div>
            {shown.map(([family, items, visible]) => {
              const nOn = items.filter((c) => selected.has(c.workflow)).length;
              const nOff = items.filter((c) => c.missing.length).length;
              return (
                <div className="family" key={family}>
                  <div className="family-head">
                    <h3 className="family-title">{family}</h3>
                    <span className="family-count">{nOn} of {items.length} selected{nOff ? `, ${nOff} not available` : ""}</span>
                    <span className="family-actions">
                      <button type="button" className="text-button" aria-label={`Select the ${words.length ? "shown " : ""}available workflows of ${family}`} onClick={() => toggle(visible.filter((c) => !c.missing.length).map((c) => c.workflow), true)}>all</button>
                      <button type="button" className="text-button" aria-label={`Clear the ${words.length ? "shown " : ""}workflows of ${family}`} onClick={() => toggle(visible.map((c) => c.workflow), false)}>none</button>
                    </span>
                  </div>
                  <div className="wf-grid">
                    {visible.map((c) => (
                      <WorkflowCheck key={c.workflow} c={c} checked={selected.has(c.workflow)} sites={tfit === "sites"} onToggle={toggle} />
                    ))}
                  </div>
                  {family === areasFamily ? areaRow : null}
                </div>
              );
            })}
            {!shown.length ? <p className="wf-none">No workflow matches the filter.</p> : null}
            {areasFamily === null ? areaRow : null}
          </Disclosure>
          {onCompose ? (
            <Disclosure id="compose" label="Compose a workflow" summary="A mixture model, a pure-component isotherm for each gas and a fitting procedure">
              <Composer options={composerOptions} onCompose={onCompose} names={info ? [info.labels.component_1, info.labels.component_2] : ["gas 1", "gas 2"]} />
            </Disclosure>
          ) : null}
        </section>
      ) : null}

      <section aria-labelledby="run-title">
        <h2 className="row-title" id="run-title">Run</h2>
        <div className="view-controls run-options">
          {temps.length > 1 ? gridT : null}
          <span className="switch-place" title={oneT && !fitOn ? "Each gas needs pure-component isotherms at two temperatures or more." : undefined}>
            <Switch id="heat-switch" label={<Term id="purefit">Temperature fit</Term>} checked={fitOn} onChange={(on) => onTfit(on ? "heat" : "")} disabled={oneT && !fitOn} />
            {oneT && !fitOn ? <span className="switch-note">Needs two temperatures or more for each gas</span> : null}
          </span>
          {fitOn ? (
            <span id="heat-method">
              <Segmented label="Method of the temperature fit" value={tfit} onChange={onTfit} options={[{ value: "heat", label: "Heat fit" }, { value: "sites", label: "Site energies" }]} />
            </span>
          ) : null}
          {tfit === "heat" && info ? (
            <label className="field">
              <span><Term id="tref">T ref (K)</Term></span>
              <select id="heat-tref" value={tref || String(info.reference_temperature ?? "")} onChange={(e) => onTref(e.target.value)}>
                {info.temperatures.map((t) => <option key={t} value={String(t)}>{t}</option>)}
              </select>
            </label>
          ) : null}
          {fitOn ? (
            <label className="field">
              <span><Term id="othertemps">Other temperatures (K)</Term></span>
              <input type="text" id="other-T" value={grid.extra} placeholder="295.15, 343.15" onChange={(e) => onGrid({ extra: e.target.value })} style={{ width: 190 }} />
            </label>
          ) : null}
        </div>
        <Disclosure id="grid-options" label="Grid" summary={gridSummary}>
          <div className="view-controls">
            {temps.length === 1 ? gridT : null}
            <NumberField label="P min (bar)" value={grid.pmin} min={0} onCommit={(v) => onGrid({ pmin: v })} />
            <NumberField label="P max (bar)" value={grid.pmax} min={0} onCommit={(v) => onGrid({ pmax: v })} />
            <NumberField label="Pressures" value={grid.np} min={3} max={41} step={1} onCommit={(v) => onGrid({ np: v })} width={80} />
            <label className="field">
              <span>Spacing</span>
              <select value={grid.log ? "log" : "lin"} onChange={(e) => onGrid({ log: e.target.value === "log" })}>
                <option value="log">Log</option>
                <option value="lin">Linear</option>
              </select>
            </label>
            <NumberField label="y1 min" value={grid.ymin} min={0} max={1} onCommit={(v) => onGrid({ ymin: v })} width={80} />
            <NumberField label="y1 max" value={grid.ymax} min={0} max={1} onCommit={(v) => onGrid({ ymax: v })} width={80} />
            <NumberField label="Compositions" value={grid.ny} min={3} max={41} step={1} onCommit={(v) => onGrid({ ny: v })} width={80} />
            <label className="field">
              <span><Term id="yextra">Also at y1</Term></span>
              <input type="text" id="grid-yextra" value={grid.yextra || ""} placeholder="0.15, 0.5" onChange={(e) => onGrid({ yextra: e.target.value })} style={{ width: 120 }} />
            </label>
            <span className="hint"><Term id="grid">About the grid</Term></span>
          </div>
        </Disclosure>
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
      {formats ? <FormatsSheet onSave={onSave} onClose={() => setFormats(false)} /> : null}
    </div>
  );
}
