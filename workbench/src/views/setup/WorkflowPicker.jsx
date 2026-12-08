import { Fragment, useState } from "react";
import { Chem } from "../../charts/MathText.jsx";
import { shortForm } from "../../shared/format.js";
import { Disclosure, ModelLink, NumberField, Tag, Term } from "../../shared/ui.jsx";
import FamilyCards from "./FamilyCards.jsx";

const plural = (n, one, many) => `${n} ${n === 1 ? one : many || one + "s"}`;
// "A", "A and B", "A, B and C".
const series = (items) => (items.length < 3 ? items.join(" and ") : `${items.slice(0, -1).join(", ")} and ${items[items.length - 1]}`);
// An id from the name of a family: "Langmuir-type forms" gives "langmuir-type-forms".
const slug = (text) => text.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "");

// The workflow that the Wilkins dialog sets.
const WILKINS = "Wilkins_selected";

// What a workflow that is not available needs, in plain words: [text before the term, term id, term text, text after it].
// The keys are the texts of ``missing`` in the catalog. An input without an entry is an input of the command line tool.
const NEEDS = {
  "binary calibration": ["a ", "binary", "Binary calibration", " table (step 1)"],
  "area ratios": ["the ", "areas", "area ratios", " R1 and R2"],
  "a shared site capacity": ["the site capacity of the CAMT workflows (Conditions, extra inputs)"],
  "temperature-specific model parameters": ["a model parameters file (Conditions, extra inputs)"],
  "a dry mixture": ["a mixture without water"],
};
const NO_LOADINGS = /^a result as loadings/;

// What a workflow that is not available needs, as text for a title attribute.
function needText(c) {
  const inputs = c.missing.filter((m) => !NO_LOADINGS.test(m)).map((m) => (NEEDS[m] || [m]).filter((part, i) => i !== 1).join(""));
  return [
    inputs.length ? `Needs ${series(inputs)}.` : "",
    c.missing.some((m) => NO_LOADINGS.test(m)) ? "Gives adsorbed compositions and no loadings." : "",
    c.other ? "Command line tool only." : "",
  ].filter(Boolean).join(" ");
}

// The same sentences for the row. The words of the glossary open their explanation.
function Need({ c }) {
  const inputs = c.missing.filter((m) => !NO_LOADINGS.test(m));
  return (
    <span className="pk-need">
      {inputs.length ? "Needs " : null}
      {inputs.map((m, i) => {
        const [before, term, word, after] = NEEDS[m] || [m];
        return (
          <Fragment key={m}>
            {i === 0 ? "" : i === inputs.length - 1 ? " and " : ", "}
            {before}
            {term ? <Term id={term}>{word}</Term> : null}
            {after}
          </Fragment>
        );
      })}
      {inputs.length ? ". " : null}
      {c.missing.some((m) => NO_LOADINGS.test(m)) ? "Gives adsorbed compositions and no loadings. " : null}
      {c.other ? <><Term id="cli">Command line tool</Term> only.</> : null}
    </span>
  );
}

// One workflow in one row: the check box, the ID, the model and the fit. A workflow that is not available gives
// the input that it needs in the place of the fit. A row has one tag at most. The source is a small link at the end.
function WorkflowRow({ c, checked, sites, onToggle, onWilkins }) {
  const off = c.missing.length > 0;
  const activity = c.activity_label && !c.fit.toLowerCase().includes(c.activity_label.toLowerCase()) ? `; ${c.activity_label}` : "";
  // The facts that have no tag in the row are in the title of the row.
  const facts = [c.binary ? " It fits to the Binary calibration table." : "", c.areas ? " It uses the area ratios." : "", sites && c.temperature ? " With the site energies, it fits all temperatures of a gas together." : ""].join("");
  const source = c.origin && (c.origin.authors || c.origin.year) ? ` Source: ${[c.origin.authors, c.origin.year].filter(Boolean).join(", ")}.` : "";
  const title = `${c.workflow}: ${shortForm(c.form)}, ${c.fit}${activity}.` + facts + (off ? ` Not available. ${needText(c)}` : "") + source;
  // The tag with the most weight for the choice: binary data, then area ratios, then the site energies.
  const tag = off ? null
    : c.binary ? <Tag><Term id="binary">binary</Term></Tag>
    : c.areas ? <Tag><Term id="areas">areas</Term></Tag>
    : sites && c.temperature ? <Tag kind="rep"><Term id="purefit">ΔU</Term></Tag>
    : null;
  return (
    <label className={"wf-check" + (off ? " is-off" : "")} title={title}>
      <input type="checkbox" checked={checked} disabled={off} onChange={(e) => onToggle([c.workflow], e.target.checked)} />
      <code>{c.workflow}</code>
      <span className="pk-desc">
        <span className="pk-model">{c.form}</span>
        {off ? <Need c={c} /> : <span className="pk-fit">{c.fit + activity}</span>}
      </span>
      <span className="pk-end">
        {tag}
        {c.workflow === WILKINS && onWilkins ? <button type="button" className="text-button" aria-label="Wilkins fit and pairing options" onClick={onWilkins}>Options</button> : null}
        {c.origin && c.origin.url ? <ModelLink origin={c.origin} label={`Formulation source for ${c.workflow}`} /> : null}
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
      setNote({ ok: true, text: entry.registered ? `This combination is the library workflow ${entry.workflow}. It is selected.` : `${entry.workflow} is in the workflow list under Composed workflows and is selected.` });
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

// The families that are open. The page keeps them until it is loaded again, as a Disclosure does.
const OPEN = new Set();

// The workflows of the run. At the top: the selection (default, all or none) and its size, then the model families
// as cards that select or clear a whole family. Below them, closed at first: the list by family with a filter, the
// composer and the Wilkins options. The area ratios are in the
// family of the workflows that need them.
export default function WorkflowPicker({ session, selected, onSelect, tfit, areas, onAreas, onWilkins, onClearWilkins, composerOptions, onCompose }) {
  const info = session && session.info;
  const [query, setQuery] = useState("");
  const [open, setOpen] = useState(() => new Set(OPEN));
  // With a filter, each shown family is open. This set has the families that the person closed during the filter.
  const [shut, setShut] = useState(() => new Set());
  const catalog = session ? session.catalog : [];

  // The families in the order of the engine (the order of their first model; the control is last).
  const familyOf = (c) => (c.control ? "Control" : c.composed ? "Composed workflows" : c.family);
  const families = new Map();
  for (const c of catalog) {
    if (!families.has(familyOf(c))) families.set(familyOf(c), []);
    families.get(familyOf(c)).push(c);
  }
  const usable = catalog.filter((c) => !c.missing.length);
  const presets = { pure: usable.filter((c) => c.pure_preset).map((c) => c.workflow), all: usable.map((c) => c.workflow), none: [] };
  const preset = (kind) => onSelect(new Set(presets[kind]));
  const toggle = (ids, on) => {
    const next = new Set(selected);
    for (const id of ids) (on ? next.add(id) : next.delete(id));
    onSelect(next);
  };
  // The selection that is active: one of the three buttons, or a custom selection after a change in the list.
  const same = (ids) => ids.length === selected.size && ids.every((id) => selected.has(id));
  const mode = selected.size === 0 ? "none" : same(presets.pure) ? "pure" : same(presets.all) ? "all" : "custom";
  const nFamilies = [...families.values()].filter((items) => items.some((c) => selected.has(c.workflow))).length;

  // The filter keeps the workflows whose ID, model, fit or family contains each word of the query.
  const words = query.toLowerCase().split(/\s+/).filter(Boolean);
  const filtered = words.length > 0;
  const matches = (c) => {
    const text = [c.workflow, c.form, c.fit, c.activity_label, familyOf(c)].join(" ").toLowerCase();
    return words.every((w) => text.includes(w));
  };
  const shown = [...families].map(([family, items]) => [family, items, items.filter(matches)]).filter(([, , items]) => items.length);
  const nShown = shown.reduce((n, [, , items]) => n + items.length, 0);
  const search = (text) => {
    setQuery(text);
    if (!text.trim()) setShut(new Set());
  };
  const isOpen = (family) => (filtered ? !shut.has(family) : open.has(family));
  const openFamily = (family, on) => {
    if (filtered) {
      setShut((s) => { const next = new Set(s); (on ? next.delete(family) : next.add(family)); return next; });
    } else {
      (on ? OPEN.add(family) : OPEN.delete(family));
      setOpen(new Set(OPEN));
    }
  };
  const allOpen = shown.length > 0 && shown.every(([family]) => isOpen(family));
  const openAll = (on) => {
    if (filtered) {
      setShut(new Set(on ? [] : shown.map(([family]) => family)));
    } else {
      OPEN.clear();
      if (on) for (const family of families.keys()) OPEN.add(family);
      setOpen(new Set(OPEN));
    }
  };
  // The area ratios go below the family of the workflows that need them, or below the list.
  const areasFamily = ([...families].find(([, items]) => items.some((c) => c.areas)) || [null])[0];
  const withAreas = catalog.filter((c) => c.areas).map((c) => c.workflow);
  const nOff = catalog.length - usable.length;
  const recorded = Object.keys((info && info.wilkins_conditions) || {}).map(Number).sort((a, b) => a - b);

  const areaRow = (
    <div className="view-controls pk-areas" id="needs">
      <span className="hint"><Term id="areas">Area ratios</Term> for {withAreas.length && withAreas.length < 4 ? series(withAreas) : "the workflows that need them"}</span>
      <NumberField label={<Chem text={`R1, ${info ? info.labels.component_1 : "gas 1"}`} />} value={areas[0]} min={0} onCommit={(v) => onAreas([v, areas[1]])} width={92} />
      <NumberField label={<Chem text={`R2, ${info ? info.labels.component_2 : "gas 2"}`} />} value={areas[1]} min={0} onCommit={(v) => onAreas([areas[0], v])} width={92} />
      <button type="button" className="button" id="equal-areas" onClick={() => onAreas(["1", "1"])}>Use 1 and 1</button>
    </div>
  );

  if (!catalog.length) return null;
  return (
    <section className="panel picker" aria-labelledby="workflows-title">
      <div className="panel-head">
        <h2 className="panel-title" id="workflows-title">Models to run</h2>
      </div>
      <div className="panel-body">
        <div className="pk-choice">
          <div className="segmented" role="group" aria-label="Selection of the workflows">
            <button type="button" id="preset-pure" className={mode === "pure" ? "is-on" : ""} aria-pressed={mode === "pure"} title="Each available workflow that needs only the two pure-component isotherms" onClick={() => preset("pure")}>Default</button>
            <button type="button" id="preset-all" className={mode === "all" ? "is-on" : ""} aria-pressed={mode === "all"} title="Each available workflow" onClick={() => preset("all")}>All</button>
            <button type="button" id="preset-none" className={mode === "none" ? "is-on" : ""} aria-pressed={mode === "none"} title="Clear the selection" onClick={() => preset("none")}>None</button>
          </div>
          <p className="pk-status" id="wf-status" aria-live="polite">
            {mode === "custom" ? <><Tag>Custom selection</Tag>{" "}</> : null}
            <span id="wf-count">{selected.size} selected</span> of {catalog.length} <Term id="workflow">workflows</Term>
            {nFamilies ? `, in ${plural(nFamilies, "family", "families")}` : ""}
          </p>
          <span className="hint"><Term id="presets">About these choices</Term></span>
        </div>

        <FamilyCards families={families} selected={selected} onToggle={toggle} />

        <Disclosure id="workflows" label="Workflow list" summary={`Select single workflows${nOff ? `. ${nOff} of ${catalog.length} are not available` : ""}`}>
          <div className="pk-tools">
            <label className="pk-filter">
              <span className="visually-hidden">Filter the workflows</span>
              <input type="search" id="wf-filter" value={query} placeholder="Filter by ID, model or family" autoComplete="off" spellCheck={false} onChange={(e) => search(e.target.value)} onKeyDown={(e) => e.key === "Escape" && search("")} />
            </label>
            {filtered ? <span className="list-caption" id="wf-shown" aria-live="polite">{nShown} of {catalog.length} shown</span> : null}
            {shown.length ? <button type="button" className="text-button" id="wf-expand" onClick={() => openAll(!allOpen)}>{allOpen ? "Close all families" : "Open all families"}</button> : null}
            <span className="hint"><Term id="unavailable">Workflows that are not available</Term></span>
          </div>
          <div className="pk-families">
            {shown.map(([family, items, visible]) => {
              const nOn = items.filter((c) => selected.has(c.workflow)).length;
              const nOffHere = items.filter((c) => c.missing.length).length;
              const on = isOpen(family);
              const bodyId = `wf-family-${slug(family)}`;
              const count = filtered
                ? `${visible.length} of ${items.length} shown, ${visible.filter((c) => selected.has(c.workflow)).length} selected`
                : `${nOn} of ${items.length} selected${nOffHere ? `, ${nOffHere} not available` : ""}`;
              return (
                <div className={"pk-family" + (on ? " is-open" : "")} key={family}>
                  <div className="pk-family-head">
                    <h3 className="pk-family-title">
                      <button type="button" className="pk-family-toggle" aria-expanded={on} aria-controls={bodyId} onClick={() => openFamily(family, !on)}>
                        <span className="pk-mark" aria-hidden="true" />
                        <span className="pk-family-text">
                          <span className="pk-family-name">{family}</span>
                          <span className="pk-family-count">{count}</span>
                        </span>
                      </button>
                    </h3>
                    <span className="pk-family-actions">
                      <button type="button" className="text-button" aria-label={`Select ${filtered ? "shown" : "all"} available workflows of ${family}`} onClick={() => toggle(visible.filter((c) => !c.missing.length).map((c) => c.workflow), true)}>{filtered ? "Select shown" : "Select all"}</button>
                      <button type="button" className="text-button" aria-label={`Clear ${filtered ? "shown" : "the"} workflows of ${family}`} onClick={() => toggle(visible.map((c) => c.workflow), false)}>{filtered ? "Clear shown" : "Clear"}</button>
                    </span>
                  </div>
                  <div className="pk-family-body" id={bodyId} hidden={!on}>
                    <div className="pk-cols" aria-hidden="true">
                      <span />
                      <span>Workflow</span>
                      <span>Model</span>
                      <span>Fit</span>
                    </div>
                    {visible.map((c) => (
                      <WorkflowRow key={c.workflow} c={c} checked={selected.has(c.workflow)} sites={tfit === "sites"} onToggle={toggle} onWilkins={onWilkins} />
                    ))}
                    {family === areasFamily ? areaRow : null}
                  </div>
                </div>
              );
            })}
          </div>
          {!shown.length ? <p className="pk-none">No workflow matches the filter.</p> : null}
          {areasFamily === null ? areaRow : null}
        </Disclosure>

        {onCompose ? (
          <Disclosure id="compose" label="Compose a workflow" summary="A mixture model, a pure-component isotherm for each gas and a fitting procedure">
            <Composer options={composerOptions} onCompose={onCompose} names={info ? [info.labels.component_1, info.labels.component_2] : ["gas 1", "gas 2"]} />
          </Disclosure>
        ) : null}

        <div className="pk-option">
          <button type="button" className="text-button" id="configure-wilkins" onClick={onWilkins}>Wilkins fit and pairing options</button>
          <span className="pk-option-note">
            {recorded.length ? (
              <>
                Choices recorded at {recorded.join(", ")} K.{" "}
                {onClearWilkins ? <button type="button" className="text-button" id="clear-wilkins" onClick={onClearWilkins}>Clear choices entered here</button> : null}
              </>
            ) : (
              <>For the workflow <code>{WILKINS}</code>. Opens a dialog.</>
            )}
          </span>
        </div>
      </div>
    </section>
  );
}
