import { useState } from "react";
import { shortForm } from "../format.js";
import LineChart from "../charts/LineChart.jsx";
import { NumberField, Segmented, Tag } from "../ui.jsx";

// Color of the isotherm at position i of n, from blue (lowest temperature) through purple to red.
const tone = (i, n) => `hsl(${Math.round(215 + (n > 1 ? (155 * i) / (n - 1) : 0)) % 360} 68% 42%)`;

const SLOTS = [
  { key: "pure_1", title: "Pure isotherm 1", required: true, columns: "T_K, f_bar, q_mol_kg" },
  { key: "pure_2", title: "Pure isotherm 2", required: true, columns: "T_K, f_bar, q_mol_kg" },
  { key: "states", title: "Binary states", columns: "T_K, P_bar_abs, y1, q1_ref_mol_kg, q2_ref_mol_kg" },
  { key: "calibration", title: "Binary calibration", columns: "T_K, P_bar_abs, y1, q1_ref_mol_kg, q2_ref_mol_kg" },
];

function Slot({ slot, text, name, onFile }) {
  const rows = text ? text.trim().split(/\r?\n/).length - 1 : 0;
  return (
    <label className={"slot" + (text ? " has" : "")}>
      <span className="slot-title">
        {slot.title}
        {slot.required ? null : <Tag>optional</Tag>}
      </span>
      <code className="slot-cols">{slot.columns}</code>
      <input
        type="file"
        accept=".csv,text/csv,text/plain"
        onChange={async (e) => {
          const file = e.target.files[0];
          if (file) onFile(slot.key, await file.text(), file.name);
          e.target.value = "";
        }}
      />
      <span className="slot-file">{text ? `${name || "loaded"}, ${rows} rows` : "CSV file"}</span>
    </label>
  );
}

export default function DataView({ files, names, onFile, examples, example, onExample, onClear, areas, onAreas, session, dataError, selected, onSelect, grid, onGrid, onRun, canRun, runNote, progress, runError }) {
  const info = session && session.info;
  const [choice, setChoice] = useState(examples[0].id);
  const [axes, setAxes] = useState("lin");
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
            <Slot key={slot.key} slot={slot} text={files[slot.key]} name={names[slot.key]} onFile={onFile} />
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
          <NumberField label="Area ratio R1" value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
          <NumberField label="R2 (Chen gL only)" value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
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
            <p className="footnote" style={{ margin: "0 0 4px" }}>Point at an ID for its model form and fit. Greyed IDs need binary calibration or area ratios.</p>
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
                      </span>
                    </label>
                  ))}
                </div>
              </div>
            ))}
          </>
        ) : (
          <p className="list-caption">Load both pure isotherms.</p>
        )}
      </section>

      <section>
        <h2 className="row-title">3. Grid</h2>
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
    </div>
  );
}
