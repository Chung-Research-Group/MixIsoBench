import { useState } from "react";
import { Chem } from "../../charts/MathText.jsx";
import { shortForm } from "../../shared/format.js";
import { Disclosure, ModelLink, NumberField, Tag, Term } from "../../shared/ui.jsx";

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

// The workflows of the run: the selection buttons, the list by family with a filter, the area ratios of the
// workflows that need them, the composer and the link to the Wilkins options.
export default function WorkflowPicker({ session, selected, onSelect, tfit, areas, onAreas, onWilkins, onClearWilkins, composerOptions, onCompose }) {
  const info = session && session.info;
  const [query, setQuery] = useState("");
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

  const areaRow = (
    <div className="view-controls" id="needs">
      <span className="hint"><Term id="areas">Area ratios</Term> for the workflows with the tag areas</span>
      <NumberField label={<Chem text={`R1, ${info ? info.labels.component_1 : "gas 1"}`} />} value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
      <NumberField label={<Chem text={`R2, ${info ? info.labels.component_2 : "gas 2"}`} />} value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
      <button type="button" className="button" id="equal-areas" onClick={() => onAreas(["1", "1"])}>1 and 1</button>
    </div>
  );

  if (!catalog.length) return null;
  return (
    <section className="picker" aria-labelledby="workflows-title">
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
  );
}
