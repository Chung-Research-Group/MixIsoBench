import { Disclosure, NumberField, Segmented, Switch, Term } from "../../shared/ui.jsx";

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
// "A", "A and B", "A, B and C".
const list = (items) => (items.length < 3 ? items.join(" and ") : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`);

// The conditions of the run: the temperatures, the temperature fit, the grid of pressures and compositions,
// and the inputs that some workflows need in addition to the tables.
export default function RunSettings({ session, files, names, onFile, dataError, tfit, onTfit, tref, onTref, grid, onGrid }) {
  const info = session && session.info;
  const catalog = session ? session.catalog : [];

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

  return (
    <section className="run-settings" aria-labelledby="run-title">
      <h2 className="row-title" id="run-title">Conditions</h2>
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
      {modelError ? <p className="error" id="data-error">{dataError}</p> : null}
    </section>
  );
}
