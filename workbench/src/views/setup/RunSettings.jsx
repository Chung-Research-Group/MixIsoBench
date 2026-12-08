import { Chem } from "../../charts/MathText.jsx";
import { Callout, Disclosure, NumberField, Panel, Segmented, Switch, Term } from "../../shared/ui.jsx";

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;
// "A", "A and B", "A, B and C".
const list = (items) => (items.length < 3 ? items.join(" and ") : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`);
const capital = (text) => text.charAt(0).toUpperCase() + text.slice(1);

// Saturation fugacities of the extended BET workflows, kept as the CSV text of --saturation-fugacity
// (T_K, component 1 or 2, f_sat_bar). Key of a value: "T|component".
const readSaturation = (text) => {
  const out = {};
  (text || "").split(/\r?\n/).slice(1).forEach((line) => {
    const [t, c, f] = line.split(",").map((v) => v.trim());
    if (t && c && f) out[`${Number(t)}|${c}`] = f;
  });
  return out;
};
const writeSaturation = (values) => {
  const rows = Object.entries(values)
    .filter(([, f]) => f !== "" && f != null)
    .map(([key, f]) => `${key.replace("|", ",")},${f}`);
  return rows.length ? ["T_K,component,f_sat_bar", ...rows].join("\n") + "\n" : "";
};

// The conditions of the run in one panel: the temperatures, the temperature fit, the grid of pressures and
// compositions, and the inputs that some workflows need in addition to the tables.
// A first run needs no change here, so the grid and the extra inputs are closed at first.
export default function RunSettings({ session, files, names, onFile, dataError, tfit, onTfit, tref, onTref, grid, onGrid }) {
  const info = session && session.info;
  const catalog = session ? session.catalog : [];

  // Inputs that some workflows need in addition to the tables.
  const waiting = (input) => catalog.filter((c) => c.missing.includes(input)).map((c) => c.workflow);
  const needCapacity = waiting("a shared site capacity");
  const needParameters = waiting("temperature-specific model parameters");
  const modelError = !!dataError && /^(Model parameters|Shared site capacity|Saturation fugacity)/.test(dataError);
  const saturation = readSaturation(files.saturation);
  const nSaturation = Object.keys(saturation).length;
  const given = [
    files.site_capacity ? `site capacity ${files.site_capacity} mol/kg` : "",
    nSaturation ? `${nSaturation} saturation ${nSaturation === 1 ? "fugacity" : "fugacities"}` : "",
    files.model_inputs ? `parameters from ${names.model_inputs || "a file"}` : "",
  ].filter(Boolean);
  const nWaiting = needCapacity.length + needParameters.length;
  const modelSummary = modelError
    ? "Error, see the message below"
    : given.length
      ? capital(given.join(", ")) + (nWaiting ? `; ${plural(nWaiting, "workflow")} still need${nWaiting === 1 ? "s" : ""} an input` : "")
      : "Optional" + (nWaiting ? `. ${plural(nWaiting, "workflow")} ${nWaiting === 1 ? "is" : "are"} available only with them` : "");

  // The temperature fit needs two temperatures or more for each gas. A fit that is on can always go off.
  const fitOn = tfit === "heat" || tfit === "sites";
  const oneT = !!(info && info.isotherms && info.isotherms.some((curves) => curves.length < 2));
  const fitNote = fitOn
    ? "On: the pure-component fit has a temperature term."
    : oneT
      ? "Not available: each gas needs pure-component isotherms at two temperatures or more."
      : "Off: a separate fit of the pure-component isotherms at each temperature.";
  const temps = info ? info.temperatures.map(String) : [];
  const gas1 = info ? info.labels.component_1 : "gas 1";
  const gas2 = info ? info.labels.component_2 : "gas 2";

  const range = grid.pmin !== "" && grid.pmax !== "" ? ` from ${grid.pmin} to ${grid.pmax} bar` : "";
  const gridSummary = `${grid.np} pressures${range}, ${grid.log ? "log" : "linear"} spacing; ${grid.ny} compositions from y1 = ${grid.ymin} to ${grid.ymax}${grid.yextra ? `, also ${grid.yextra}` : ""}`;

  return (
    <Panel id="conditions" className="run-settings" title={<span id="run-title">Conditions</span>} note={info ? "A first run needs no change here." : undefined}>
      {info ? (
        <div className="run-basics">
          {temps.length ? (
            <div className="field">
              <span id="grid-T-label"><Term id="runtemps">{temps.length === 1 ? "Temperature of the run (K)" : "Temperatures of the run (K)"}</Term></span>
              <div className="run-chips" id="grid-T" role="group" aria-labelledby="grid-T-label">
                {temps.map((t) => {
                  const on = grid.temps.includes(t);
                  const last = on && grid.temps.length === 1;
                  return (
                    <button key={t} type="button" className={"run-chip" + (on ? " is-on" : "")} aria-pressed={on} title={last ? "A run needs one temperature or more" : undefined} onClick={() => (last ? null : onGrid({ temps: on ? grid.temps.filter((v) => v !== t) : [...grid.temps, t] }))}>
                      <span className="run-chip-mark" aria-hidden="true" />
                      {t}
                    </button>
                  );
                })}
              </div>
            </div>
          ) : null}
          <div className="run-fit">
            <div className="run-fit-row">
              <Switch id="heat-switch" label={<Term id="purefit">Temperature fit</Term>} checked={fitOn} onChange={(on) => onTfit(on ? "heat" : "")} disabled={oneT && !fitOn} />
              <span className="run-fit-note">{fitNote}</span>
            </div>
            {fitOn ? (
              <div className="run-fit-options">
                <div className="field">
                  <span>Method</span>
                  <span id="heat-method">
                    <Segmented label="Method of the temperature fit" value={tfit} onChange={onTfit} options={[{ value: "heat", label: "Heat fit" }, { value: "sites", label: "Site energies" }]} />
                  </span>
                </div>
                {tfit === "heat" ? (
                  <label className="field">
                    <span><Term id="tref">Reference temperature (K)</Term></span>
                    <select id="heat-tref" value={tref || String(info.reference_temperature ?? "")} onChange={(e) => onTref(e.target.value)}>
                      {info.temperatures.map((t) => <option key={t} value={String(t)}>{t}</option>)}
                    </select>
                  </label>
                ) : null}
                <label className="field run-wide">
                  <span><Term id="othertemps">Other temperatures (K)</Term></span>
                  <input type="text" id="other-T" value={grid.extra} placeholder="295.15, 343.15" onChange={(e) => onGrid({ extra: e.target.value })} />
                </label>
              </div>
            ) : null}
          </div>
        </div>
      ) : null}
      {info ? (
        <Disclosure id="grid-options" label="Grid of pressures and compositions" summary={gridSummary}>
          <div className="run-groups">
            <fieldset className="run-group">
              <legend>Total pressure</legend>
              <div className="run-fields">
                <NumberField label="P min (bar)" value={grid.pmin} min={0} onCommit={(v) => onGrid({ pmin: v })} width={100} />
                <NumberField label="P max (bar)" value={grid.pmax} min={0} onCommit={(v) => onGrid({ pmax: v })} width={100} />
                <NumberField label="Number of pressures" value={grid.np} min={3} max={41} step={1} onCommit={(v) => onGrid({ np: v })} width={100} />
                <label className="field">
                  <span>Spacing</span>
                  <select value={grid.log ? "log" : "lin"} onChange={(e) => onGrid({ log: e.target.value === "log" })}>
                    <option value="log">Logarithmic</option>
                    <option value="lin">Linear</option>
                  </select>
                </label>
              </div>
            </fieldset>
            <fieldset className="run-group">
              <legend>Gas composition y1 (mole fraction of <Chem text={gas1} />)</legend>
              <div className="run-fields">
                <NumberField label="y1 min" value={grid.ymin} min={0} max={1} onCommit={(v) => onGrid({ ymin: v })} width={88} />
                <NumberField label="y1 max" value={grid.ymax} min={0} max={1} onCommit={(v) => onGrid({ ymax: v })} width={88} />
                <NumberField label="Number of compositions" value={grid.ny} min={3} max={41} step={1} onCommit={(v) => onGrid({ ny: v })} width={100} />
                <label className="field">
                  <span><Term id="yextra">Also at y1</Term></span>
                  <input type="text" id="grid-yextra" value={grid.yextra || ""} placeholder="0.15, 0.5" onChange={(e) => onGrid({ yextra: e.target.value })} />
                </label>
              </div>
            </fieldset>
          </div>
          <p className="run-about"><Term id="grid">About the grid</Term></p>
        </Disclosure>
      ) : null}
      <Disclosure id="model-inputs" label="Extra inputs for some workflows" summary={modelSummary} defaultOpen={modelError}>
        <div className="run-fields">
          <NumberField label="Site capacity of the CAMT workflows (mol/kg)" min={0} value={files.site_capacity || ""} onCommit={(v) => onFile("site_capacity", v, "")} />
          <div className="field">
            <span id="model-json-label">Model parameters file (JSON)</span>
            <span className="run-file">
              <label className="button run-file-button">
                {files.model_inputs ? "Replace file" : "Choose file"}
                <input type="file" className="visually-hidden" accept=".json,application/json" aria-labelledby="model-json-label" onChange={async (e) => {
                  const file = e.target.files[0];
                  e.target.value = "";
                  if (file) onFile("model_inputs", await file.text(), file.name);
                }} />
              </label>
              {files.model_inputs ? (
                <>
                  <span className="run-file-name" title={names.model_inputs}>{names.model_inputs}</span>
                  <button type="button" className="text-button" onClick={() => onFile("model_inputs", "", "")}>Remove</button>
                </>
              ) : null}
            </span>
          </div>
        </div>
        {temps.length ? (
          <fieldset className="run-group" id="saturation">
            <legend><Term id="fsat">Saturation fugacity of the BET workflows (bar)</Term></legend>
            {tfit === "heat" ? (
              <p className="run-needs">Not available with the heat fit, which fits each workflow at one reference temperature.</p>
            ) : (
              <div className="run-fields">
                {temps.map((t) =>
                  [1, 2].map((c) => {
                    const key = `${Number(t)}|${c}`;
                    return (
                      <NumberField
                        key={key}
                        label={<><Chem text={c === 1 ? gas1 : gas2} /> at {t} K</>}
                        min={0}
                        width={110}
                        value={saturation[key] || ""}
                        onCommit={(v) => onFile("saturation", writeSaturation({ ...saturation, [key]: v }), "")}
                      />
                    );
                  })
                )}
              </div>
            )}
          </fieldset>
        ) : null}
        {nWaiting ? (
          <p className="run-needs" id="model-needs">
            {needCapacity.length ? `${list(needCapacity)} need${needCapacity.length === 1 ? "s" : ""} the site capacity. ` : ""}
            {needParameters.length ? `${list(needParameters)} need${needParameters.length === 1 ? "s" : ""} temperature-specific model parameters.` : ""}
          </p>
        ) : null}
        <p className="run-about"><Term id="modelinputs">About these inputs</Term></p>
      </Disclosure>
      {modelError ? <Callout id="data-error" tone="bad" title="An extra input has an error">{dataError}</Callout> : null}
    </Panel>
  );
}
