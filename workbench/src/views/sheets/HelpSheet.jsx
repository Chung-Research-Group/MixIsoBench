import { useState } from "react";
import { AREA, GLOSSARY } from "../../help/glossary.js";
import { STEPS, viewFromHash } from "../../nav.js";
import { Disclosure, Sheet } from "../../shared/ui.jsx";

// What a person does in each step, in one sentence. The names of the steps come from nav.js.
const STEP_TEXT = {
  data: "Load the pure-component isotherms of the two gases, or start with an example. Binary data are optional.",
  models: "Keep the default selection of models, or change it. Then press Run.",
  results: "Read the Overview first. Consensus, Screening, Ranking and Explore show the details.",
};

// The groups of the explanations, in the order of the three-step layout: the id, the title, the views of the
// group and the keys in the order of the sheet. A key that the glossary does not have is ignored.
const GROUPS = [
  { id: "start", title: "Start", views: ["start"], keys: ["pureisotherm", "band"] },
  { id: "data", title: "Data", views: ["data"], keys: ["tables", "example", "dashed"] },
  { id: "models", title: "Models", views: ["models"], keys: ["workflow", "presets", "unavailable", "binary", "areas", "cli", "order", "composer", "composed", "runtemps", "purefit", "tref", "othertemps", "grid", "yextra", "modelinputs", "runplan"] },
  { id: "overview", title: "Overview", views: ["overview"], keys: ["selectivity", "bandwidth", "binarydata"] },
  { id: "consensus", title: "Consensus", views: ["consensus"], keys: ["consensus", "representative", "spread", "distance", "iast", "calibrated", "weight", "loo", "uncertainty", "addbinary", "measure"] },
  { id: "screening", title: "Screening", views: ["screen"], keys: ["screen", "stability", "eigenvalue", "symmetry", "nrmse", "limit", "usebox", "outside", "passed", "heat", "energy"] },
  { id: "ranking", title: "Ranking", views: ["ranking"], keys: ["ranking", "mape", "mae"] },
  { id: "explore", title: "Explore", views: ["surface", "diagrams"], keys: ["shown", "maps", "sections", "against", "composition", "spreading"] },
  { id: "general", title: "General", views: [], keys: ["units"] },
];

// An entry with no place above goes to the group of the area that wrote it (the file of the entry), and to
// General if the area has no group. Thus the sheet shows each entry of the glossary one time.
const HOME = { start: "start", data: "data", picker: "models", run: "models", overview: "overview", consensus: "consensus", tables: "screening", explore: "explore" };

function groups() {
  const placed = new Set(GROUPS.flatMap((group) => group.keys));
  const rest = Object.keys(GLOSSARY).filter((key) => !placed.has(key));
  const home = (key) => HOME[AREA[key]] || "general";
  return GROUPS.map((group) => ({ ...group, keys: [...group.keys.filter((key) => GLOSSARY[key]), ...rest.filter((key) => home(key) === group.id)] })).filter((group) => group.keys.length);
}

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The entries of a list of keys. ``groupOf`` gives the name of the group after the title (for the result of the filter).
function Entries({ keys, groupOf }) {
  return (
    <dl className="defs help-entries">
      {keys.map((key) => (
        <div key={key} data-key={key}>
          <dt>
            {GLOSSARY[key][0]}
            {groupOf ? <span className="help-entry-group">{groupOf(key)}</span> : null}
          </dt>
          <dd>{GLOSSARY[key][1]}</dd>
        </div>
      ))}
    </dl>
  );
}

// The Help sheet: how to use the page in three steps, and the explanations of the page in groups. The group of the
// open view is open at first. The filter shows the explanations with the given words from all groups.
export default function HelpSheet({ config, runtime, onClose, onGuide }) {
  const [query, setQuery] = useState("");
  const [view] = useState(viewFromHash);
  const all = groups();
  const total = all.reduce((n, group) => n + group.keys.length, 0);
  const words = query.toLowerCase().split(/\s+/).filter(Boolean);
  const matches = (key) => {
    const text = GLOSSARY[key].join(" ").toLowerCase();
    return words.every((word) => text.includes(word));
  };
  const found = words.length ? all.flatMap((group) => group.keys.filter(matches)) : [];
  const titleOf = (key) => all.find((group) => group.keys.includes(key)).title;
  return (
    <Sheet id="help" title="Help" onClose={onClose}>
      <section className="help-how" aria-labelledby="help-how-title">
        <h3 className="help-title" id="help-how-title">How to use the page</h3>
        <ol className="help-steps" id="help-steps">
          {STEPS.map((step) => (
            <li key={step.id}>
              <span className="help-step-mark" aria-hidden="true">{step.number}</span>
              <span className="help-step-text">
                <b>{step.label}.</b> {STEP_TEXT[step.id]}
              </span>
            </li>
          ))}
        </ol>
        <p className="help-tips">
          The logo opens the start view, and the data and the results stay. A word with a dotted line opens its explanation. The page runs in this browser tab, so your tables stay in the browser.
        </p>
      </section>
      <p className="help-tips help-tests">
        Screening uses the pure-component isotherms only: a stability test and an optional symmetry test.
        {onGuide ? <>{" "}<button type="button" className="text-button" id="help-consistency" aria-haspopup="dialog" onClick={onGuide}>Thermodynamic consistency of the models</button> explains these tests.</> : null}
      </p>
      <div className="help-list-head">
        <h3 className="help-title" id="help-list-title">Explanations</h3>
        <label className="field help-find">
          <span>Find an explanation</span>
          <input type="search" id="help-filter" value={query} placeholder="For example: band" autoComplete="off" spellCheck={false} onChange={(e) => setQuery(e.target.value)} />
        </label>
      </div>
      {words.length ? (
        <div className="help-result" id="help-result">
          <p className="list-caption help-found" id="help-found" aria-live="polite">{found.length} of {plural(total, "explanation")}</p>
          {found.length ? <Entries keys={found} groupOf={titleOf} /> : <p className="help-none">No explanation has these words.</p>}
        </div>
      ) : (
        <div className="help-groups" id="help-groups">
          {all.map((group) => (
            <section key={group.id} className="help-group" data-group={group.id} aria-label={group.title}>
              <Disclosure id={"help-" + group.id} label={group.title} summary={group.keys.map((key) => GLOSSARY[key][0]).join(", ")} defaultOpen={group.views.includes(view)}>
                <Entries keys={group.keys} />
              </Disclosure>
            </section>
          ))}
        </div>
      )}
      <p className="footnote">
        MixIsoBench {config.version}
        {runtime.python ? `, Python ${runtime.python}` : ""}
        {runtime.mode === "page" ? " on the page thread (this viewer blocks web workers, so the page pauses during each fit)" : ""}. The fits and error metrics are those of <code>mixisobench predict</code>.{" "}
        <a href={config.repository} target="_blank" rel="noopener noreferrer">Source and workflow list</a>
      </p>
    </Sheet>
  );
}
