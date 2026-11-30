import { useState } from "react";
import { shortForm } from "../format.js";
import LineChart from "../charts/LineChart.jsx";
import { Disclosure, ModelLink, NumberField, Segmented, Switch, Tag, Term } from "../ui.jsx";
import Formats, { TABLES } from "./Formats.jsx";
import { Chem } from "../charts/MathText.jsx";

// Color of the isotherm at position i of n, from blue (lowest temperature) through purple to red.
const tone = (i, n) => `hsl(${Math.round(215 + (n > 1 ? (155 * i) / (n - 1) : 0)) % 360} 68% 42%)`;

const SLOTS = [
  { key: "pure_1", title: "Pure isotherm 1", required: true, many: true, table: 0 },
  { key: "pure_2", title: "Pure isotherm 2", required: true, many: true, table: 0 },
  { key: "states", title: "Binary states", table: 1 },
  { key: "calibration", title: "Binary calibration", table: 2 },
];

// Notes of the AIF reader, each given once. A note that is the same at each temperature loses its temperature.
function brief(notes) {
  const tail = (note) => note.slice(note.indexOf(": ") + 2);
  const counts = new Map();
  for (const note of notes) counts.set(tail(note), (counts.get(tail(note)) || 0) + 1);
  const files = new Set(notes.map((note) => note.slice(0, note.indexOf(": ")))).size;
  return [...new Set(notes.map((note) => (counts.get(tail(note)) === files ? tail(note) : note)))];
}

// A table slot in one compact box. The file input covers the box, so a click or a dropped file goes to it.
// While no table is loaded, each slot shows the header line of its table. The Table formats sheet shows the full layout.
// A pure isotherm can be several files.
function Slot({ slot, value, converted, name, sample, onFile }) {
  const text = converted || (typeof value === "string" ? value : "");
  const rows = text ? text.trim().split(/\r?\n/).length - 1 : 0;
  return (
    <label className={"slot" + (value ? " has" : "")}>
      <span className="slot-title">
        {slot.title}
        {slot.required ? null : <Tag>optional</Tag>}
      </span>
      {value ? (
        <span className="slot-file">{`${name || "loaded"}${rows ? `, ${rows} rows` : ""}`}</span>
      ) : (
        <>
          {sample ? <pre className="slot-sample">{TABLES[slot.table].sample.split("\n")[0]}</pre> : null}
          <span className="slot-pick">{slot.many ? "Choose CSV or AIF files" : "Choose a CSV or AIF file"}</span>
        </>
      )}
      <input
        type="file"
        accept=".csv,.aif,.txt,text/csv,text/plain"
        multiple={slot.many}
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
    </label>
  );
}

export default function DataView({ tfit, onTfit, tref, onTref, files, names, onFile, onSave, examples, example, onExample, onClear, areas, onAreas, session, dataError, selected, onSelect, grid, onGrid, onRun, canRun, runNote, progress, runError, onWilkins, onClearWilkins }) {
  const info = session && session.info;
  const [choice, setChoice] = useState(examples[0].id);
  const [axes, setAxes] = useState("lin");
  const [formats, setFormats] = useState(false);
  const notes = info && info.notes ? SLOTS.filter((slot) => (info.notes[slot.key] || []).length || (session.converted || {})[slot.key]) : [];
  const loaded = examples.find((e) => e.id === example);
  const catalog = session ? session.catalog : [];
  const families = new Map();
  for (const c of catalog) {
    const family = c.control ? "Control" : c.family;
    if (!families.has(family)) families.set(family, []);
    families.get(family).push(c);
  }
  const usable = catalog.filter((c) => !c.missing.length);
  const preset = (kind) => onSelect(new Set(kind === "none" ? [] : usable.filter((c) => kind === "all" || c.pure_preset).map((c) => c.workflow)));
  const toggle = (ids, on) => {
    const next = new Set(selected);
    for (const id of ids) (on ? next.add(id) : next.delete(id));
    onSelect(next);
  };
  // The temperature fit needs two temperatures or more for each gas. A fit that is on can always go off.
  const fitOn = tfit === "heat" || tfit === "sites";
  const oneT = !!(info && info.isotherms && info.isotherms.some((curves) => curves.length < 2));
  const temps = info ? info.temperatures.map(String) : [];
  const gridT = temps.length ? (
    <div className="field">
      <span>T (K)</span>
      <div className="segmented" id="grid-T" role="group" aria-label="Temperatures">
        {temps.map((t) => {
          const on = grid.temps.includes(t);
          return (
            <button key={t} type="button" className={on ? "is-on" : ""} aria-pressed={on} onClick={() => (on && grid.temps.length === 1 ? null : onGrid({ temps: on ? grid.temps.filter((v) => v !== t) : [...grid.temps, t] }))}>{t}</button>
          );
        })}
      </div>
    </div>
  ) : null;
  const range = grid.pmin !== "" && grid.pmax !== "" ? `, ${grid.pmin} to ${grid.pmax} bar` : "";
  const gridSummary = `${grid.np} pressures${range}, ${grid.log ? "log" : "linear"}; ${grid.ny} compositions, y1 ${grid.ymin} to ${grid.ymax}`;
  return (
    <div className="view stack data-view">
      <section>
        <div className="view-controls head-row">
          <h2 className="row-title">Tables</h2>
          <label className="field">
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
            <Slot key={slot.key} slot={slot} value={files[slot.key]} converted={session && session.converted ? session.converted[slot.key] : null} name={names[slot.key]} sample={!SLOTS.some((each) => files[each.key])} onFile={onFile} />
          ))}
        </div>
        <details className="field">
          <summary>Model-specific inputs</summary>
          <div className="view-controls">
            <NumberField label="CAMT site capacity (mol/kg)" min={0} value={files.site_capacity || ""} onCommit={(v) => onFile("site_capacity", v, "")} width={106} />
            <label>Model parameters (JSON) <input type="file" accept=".json,application/json" onChange={async (e) => {
              const file = e.target.files[0];
              e.target.value = "";
              if (file) onFile("model_inputs", await file.text(), file.name);
            }} /></label>
            {files.model_inputs && <button type="button" className="text-button" onClick={() => onFile("model_inputs", "", "")}>Remove {names.model_inputs}</button>}
          </div>
        </details>
        {dataError ? <p className="error" id="data-error">{dataError}</p> : null}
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
                {info.n_states ? `, ${info.n_states} binary states` : ""}
                {Object.keys(info.calibration).length ? `, ${Object.values(info.calibration).reduce((a, b) => a + b, 0)} calibration states` : ""}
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
                <Segmented small label="Axes of the pure isotherms" value={axes} onChange={setAxes} options={[{ value: "lin", label: "Linear" }, { value: "log", label: "Log" }]} />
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
        <section>
          <div className="view-controls head-row">
            <h2 className="row-title">Workflows</h2>
            <button type="button" className="button" id="preset-pure" onClick={() => preset("pure")}>Pure data</button>
            <button type="button" className="button" id="preset-all" onClick={() => preset("all")}>All</button>
            <button type="button" className="button" id="preset-none" onClick={() => preset("none")}>None</button>
            <button type="button" className="text-button" id="configure-wilkins" onClick={onWilkins}>Wilkins fit and pairing options</button>
          </div>
          {Object.keys(info.wilkins_conditions || {}).length > 0 && <p className="list-caption">
            Wilkins fit and pairing choices recorded at {Object.keys(info.wilkins_conditions).map(Number).sort((a, b) => a - b).join(", ")} K.{" "}
            {onClearWilkins && <button type="button" className="text-button" id="clear-wilkins" onClick={onClearWilkins}>Clear choices entered here</button>}
          </p>}
          <Disclosure id="workflows" label="List" summary={<><span id="wf-count">{selected.size} selected</span> of {catalog.length}</>}>
            {[...families].map(([family, items]) => (
              <div className="family" key={family}>
                <div className="family-head">
                  <span>{family}</span>
                  <button type="button" className="text-button" onClick={() => toggle(items.filter((c) => !c.missing.length).map((c) => c.workflow), true)}>all</button>
                  <button type="button" className="text-button" onClick={() => toggle(items.map((c) => c.workflow), false)}>none</button>
                </div>
                <div className="wf-grid">
                  {items.map((c) => (
                    <label key={c.workflow} className={"wf-check" + (c.missing.length ? " off" : "")} title={`${shortForm(c.form)}: ${c.fit}` + (c.missing.length ? `. Needs ${c.missing.join(" and ")}` : "")}>
                      <input type="checkbox" checked={selected.has(c.workflow)} disabled={c.missing.length > 0} onChange={(e) => toggle([c.workflow], e.target.checked)} />
                      <span>
                        {c.activity_label && <span className="activity-label">{c.activity_label}</span>}
                        <code>{c.workflow}</code>
                        {c.binary ? <Tag><Term id="binary">binary</Term></Tag> : null}
                        {c.areas ? <Tag><Term id="areas">areas</Term></Tag> : null}
                        {c.other ? <Tag><Term id="cli">CLI</Term></Tag> : null}
                        {tfit === "sites" && c.temperature ? <Tag kind="rep"><Term id="purefit">ΔU</Term></Tag> : null}
                        <ModelLink origin={c.origin} label={`Formulation source for ${c.workflow}`} />
                      </span>
                    </label>
                  ))}
                </div>
              </div>
            ))}
            <div className="view-controls" id="needs">
              <span className="hint"><Term id="areas">Area ratios</Term></span>
              <NumberField label={<Chem text={`R1, ${info ? info.labels.component_1 : "gas 1"}`} />} value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
              <NumberField label={<Chem text={`R2, ${info ? info.labels.component_2 : "gas 2"}`} />} value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
              <button type="button" className="button" id="equal-areas" onClick={() => onAreas(["1", "1"])}>1 and 1</button>
            </div>
          </Disclosure>
        </section>
      ) : null}

      <section>
        <h2 className="row-title">Run</h2>
        <div className="view-controls">
          {temps.length > 1 ? gridT : null}
          <span className="switch-place" title={oneT && !fitOn ? "Each gas needs pure isotherms at two temperatures or more." : undefined}>
            <Switch id="heat-switch" label={<Term id="purefit">Temperature fit</Term>} checked={fitOn} onChange={(on) => onTfit(on ? "heat" : "")} disabled={oneT && !fitOn} />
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
            <span className="hint"><Term id="grid">About the grid</Term></span>
          </div>
        </Disclosure>
        <div className="view-controls run-row">
          <button type="button" className="button primary" id="run" disabled={!canRun} onClick={onRun}>Run</button>
          <span className="list-caption" id="run-note">{progress ? progress.label : runNote || (grid.temps.length > 1 ? `${grid.temps.length} temperatures, ${selected.size} workflows each` : "")}</span>
        </div>
        {progress ? (
          <div className="progress"><i style={{ width: `${Math.round(100 * progress.fraction)}%` }} /></div>
        ) : null}
        {runError ? <p className="error" id="run-error">{runError}</p> : null}
      </section>
      {formats ? <Formats onSave={onSave} onClose={() => setFormats(false)} /> : null}
    </div>
  );
}
