import { useState } from "react";
import { shortForm } from "../format.js";
import LineChart from "../charts/LineChart.jsx";
import { NumberField, Segmented, Tag } from "../ui.jsx";
import Formats, { TABLES } from "./Formats.jsx";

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

// A table slot. It shows the first lines of the expected layout. A pure isotherm can be several files.
function Slot({ slot, value, converted, name, onFile }) {
  const text = converted || (typeof value === "string" ? value : "");
  const rows = text ? text.trim().split(/\r?\n/).length - 1 : 0;
  return (
    <label className={"slot" + (value ? " has" : "")}>
      <span className="slot-title">
        {slot.title}
        {slot.required ? null : <Tag>optional</Tag>}
      </span>
      <pre className="slot-sample">{TABLES[slot.table].sample.split("\n").slice(0, 3).join("\n")}</pre>
      <input
        type="file"
        accept=".csv,.aif,.txt,text/csv,text/plain"
        multiple={slot.many}
        onChange={async (e) => {
          const chosen = [...e.target.files];
          if (chosen.length) {
            const texts = await Promise.all(chosen.map((file) => file.text()));
            onFile(slot.key, texts.length === 1 ? texts[0] : texts, chosen.length === 1 ? chosen[0].name : `${chosen.length} files`);
          }
          e.target.value = "";
        }}
      />
      <span className="slot-file">{value ? `${name || "loaded"}${rows ? `, ${rows} rows` : ""}` : slot.many ? "CSV file, or one AIF file for each temperature" : "CSV or AIF file"}</span>
    </label>
  );
}

export default function DataView({ tfit, onTfit, files, names, onFile, onSave, examples, example, onExample, onClear, areas, onAreas, session, dataError, selected, onSelect, grid, onGrid, onRun, canRun, runNote, progress, runError }) {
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
  const preset = (kind) => onSelect(new Set(kind === "none" ? [] : usable.filter((c) => kind === "all" || (!c.binary && !c.control)).map((c) => c.workflow)));
  const toggle = (ids, on) => {
    const next = new Set(selected);
    for (const id of ids) (on ? next.add(id) : next.delete(id));
    onSelect(next);
  };
  return (
    <div className="view stack">
      <section>
        <h2 className="row-title">1. Tables</h2>
        <div className="slots">
          {SLOTS.map((slot) => (
            <Slot key={slot.key} slot={slot} value={files[slot.key]} converted={session && session.converted ? session.converted[slot.key] : null} name={names[slot.key]} onFile={onFile} />
          ))}
        </div>
        <div className="view-controls" style={{ marginTop: 10 }}>
          <label className="field">
            <span>Example</span>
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
        {loaded ? (
          <p className="list-caption" id="example-note">
            {loaded.note}
            {loaded.source ? (
              <>
                {" "}Source:{" "}
                <a href={loaded.url} target="_blank" rel="noopener noreferrer">{loaded.source}</a>.
              </>
            ) : null}
          </p>
        ) : null}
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
        {info ? (
          <p className="list-caption" id="data-summary">
            {info.labels.material ? info.labels.material + ": " : ""}
            {info.labels.component_1} (1) and {info.labels.component_2} (2) at {info.temperatures.join(", ") || "no common"} K
            {info.n_states ? `, ${info.n_states} binary states` : ""}
            {Object.keys(info.calibration).length ? `, ${Object.values(info.calibration).reduce((a, b) => a + b, 0)} calibration states` : ""}
          </p>
        ) : null}
        {info && info.isotherms ? (
          <>
            <div className="view-controls" style={{ marginTop: 14 }}>
              <h3 className="row-title" style={{ margin: 0 }}>Pure isotherms</h3>
              <Segmented small label="Axes" value={axes} onChange={setAxes} options={[{ value: "lin", label: "Linear" }, { value: "log", label: "Log" }]} />
            </div>
            <div className="cols2" id="pure-isotherms">
              {info.isotherms.map((curves, c) => (
                <LineChart
                  key={c}
                  title={`${c ? info.labels.component_2 : info.labels.component_1}, ${curves.reduce((n, iso) => n + iso.f.length, 0)} points`}
                  xlabel="Fugacity (bar)"
                  ylabel="Loading (mol/kg)"
                  xlog={axes === "log"}
                  ylog={axes === "log"}
                  legendAt="below"
                  series={curves.flatMap((iso, i) => [
                    { color: tone(i, curves.length), width: 1.1, dash: iso.shared ? undefined : "3 3", x: iso.f, y: iso.q, legend: false },
                    { label: `${iso.T} K${iso.shared ? "" : " (one gas only)"}`, color: tone(i, curves.length), points: true, r: 2.3, x: iso.f, y: iso.q },
                  ])}
                />
              ))}
            </div>
            {info.isotherms.some((curves) => curves.some((iso) => !iso.shared)) ? <p className="footnote">Dashed: only one file has this temperature. A run does not use it.</p> : null}
          </>
        ) : null}
      </section>

      <section>
        <h2 className="row-title">2. Workflows</h2>
        {catalog.length ? (
          <>
            <div className="view-controls">
              <button type="button" className="button" onClick={() => preset("pure")}>Pure data</button>
              <button type="button" className="button" onClick={() => preset("all")}>All</button>
              <button type="button" className="button" onClick={() => preset("none")}>None</button>
              <span className="list-caption" id="wf-count" style={{ margin: 0 }}>{selected.size} selected</span>
            </div>
            <p className="footnote" style={{ margin: "0 0 4px" }}>Point at an ID for its model form and fit. Greyed IDs need more input: see below the list.</p>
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
                        <code>{c.workflow}</code>
                        {c.binary ? <Tag>binary</Tag> : null}
                        {c.areas ? <Tag>areas</Tag> : null}
                        {tfit && c.temperature ? <Tag kind="rep">ΔU</Tag> : null}
                      </span>
                    </label>
                  ))}
                </div>
              </div>
            ))}
            <div className="needs" id="needs">
              <div>
                <Tag>binary</Tag>
                <span>
                  These workflows fit an interaction parameter to measured binary loadings. Load a <b>Binary calibration</b> table. Its states must not be in the Binary states table.
                </span>
              </div>
              <div>
                <Tag>areas</Tag>
                <span>
                  The Chen generalized Langmuir workflows need two area ratios. R1 is the surface area that one adsorbed molecule of {info ? info.labels.component_1 : "gas 1"} covers, divided by the area of one vacant site. R2 is the same for {info ? info.labels.component_2 : "gas 2"}. The ratios have no unit. The page has no values for a gas: give the values for your adsorbent, or use 1 and 1 for molecules that cover one site each.{" "}
                  <a href="https://doi.org/10.1002/aic.17663" target="_blank" rel="noopener noreferrer">Hamid et al., AIChE J. 68 (2022) e17663</a>
                </span>
              </div>
              <div className="view-controls" style={{ margin: "2px 0 0" }}>
                <NumberField label={`R1, ${info ? info.labels.component_1 : "gas 1"}`} value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
                <NumberField label={`R2, ${info ? info.labels.component_2 : "gas 2"}`} value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
                <button type="button" className="button" id="equal-areas" onClick={() => onAreas(["1", "1"])}>1 and 1</button>
              </div>
            </div>
          </>
        ) : (
          <p className="list-caption">Load both pure isotherms.</p>
        )}
      </section>

      <section>
        <h2 className="row-title">3. Grid</h2>
        <div className="view-controls">
          <div className="field">
            <span>Pure fit</span>
            <Segmented label="Pure fit" value={tfit ? "t" : "each"} onChange={(v) => onTfit(v === "t")} options={[{ value: "each", label: "Each temperature" }, { value: "t", label: "exp(−ΔU/RT)" }]} />
          </div>
          {tfit ? (
            <label className="field">
              <span>Other temperatures (K)</span>
              <input type="text" id="other-T" value={grid.extra} placeholder="295.15, 343.15" onChange={(e) => onGrid({ extra: e.target.value })} style={{ width: 190 }} />
            </label>
          ) : null}
        </div>
        {tfit ? (
          <p className="footnote" id="tfit-note" style={{ margin: "0 0 8px" }}>
            The Langmuir and dual-site Langmuir workflows (tag ΔU) fit all temperatures of a gas with b(T) = b0 exp(−ΔU/RT) and constant capacities. They also give results at the other temperatures. The remaining workflows fit each temperature and have no result at a temperature without pure data.
          </p>
        ) : null}
        <div className="view-controls">
          <div className="field">
            <span>T (K)</span>
            <div className="segmented" id="grid-T" role="group" aria-label="Temperatures">
              {(info ? info.temperatures.map(String) : []).map((t) => {
                const on = grid.temps.includes(t);
                return (
                  <button key={t} type="button" className={on ? "is-on" : ""} aria-pressed={on} onClick={() => (on && grid.temps.length === 1 ? null : onGrid({ temps: on ? grid.temps.filter((v) => v !== t) : [...grid.temps, t] }))}>{t}</button>
                );
              })}
            </div>
          </div>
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
        </div>
        <div className="view-controls">
          <button type="button" className="button primary" id="run" disabled={!canRun} onClick={onRun}>Run</button>
          <span className="list-caption" id="run-note" style={{ margin: 0 }}>{progress ? progress.label : runNote || (grid.temps.length > 1 ? `${grid.temps.length} temperatures, ${selected.size} workflows each` : "")}</span>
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
