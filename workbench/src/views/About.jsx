import { useEffect } from "react";
import DATA_ENTRIES from "../glossary-data.js";
import { GLOSSARY } from "../glossary.js";

// The Help sheet lists the entries below the view that uses them. An entry with no place here goes to
// Data if it is in glossary-data.js, and to General if not, so that the sheet shows each entry.
const GROUPS = [
  ["Data", ["example", "dashed", "purefit", "tref", "othertemps", "grid", "binary", "areas", "cli"]],
  ["Screen", ["screen", "nrmse", "limit", "eigenvalue", "outside", "passed", "heat", "energy"]],
  ["Surface", ["maps", "against"]],
  ["Diagrams", ["composition", "selectivity", "spreading"]],
  ["Consensus", ["consensus", "representative", "spread", "distance", "measure"]],
  ["Ranking", ["ranking", "mape"]],
  ["General", ["units", "workflow", "order"]],
];

function groups() {
  const placed = new Set(GROUPS.flatMap(([, keys]) => keys));
  const rest = Object.keys(GLOSSARY).filter((key) => !placed.has(key));
  const home = (key) => (key in DATA_ENTRIES ? "Data" : "General");
  return GROUPS.map(([title, keys]) => [title, [...keys.filter((key) => GLOSSARY[key]), ...rest.filter((key) => home(key) === title)]]).filter(([, keys]) => keys.length);
}

export default function About({ config, runtime, onClose }) {
  useEffect(() => {
    const onKey = (event) => event.key === "Escape" && onClose();
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onClose]);
  return (
    <div className="sheet-backdrop" onClick={(e) => e.target === e.currentTarget && onClose()}>
      <div className="sheet" role="dialog" aria-modal="true" aria-label="Help" id="help">
        <div className="sheet-head">
          <h2>Help</h2>
          <button type="button" className="text-button" onClick={onClose}>Close</button>
        </div>
        <p>
          The page runs the MixIsoBench package in this browser tab. The fits and scores are those of <code>mixisobench predict</code>. Your tables stay in the browser. Click a word with a dotted line on the page to read its entry.
        </p>
        {groups().map(([title, keys]) => (
          <section key={title} className="help-group" data-group={title.toLowerCase()}>
            <h3>{title}</h3>
            <dl className="defs">
              {keys.map((key) => (
                <div key={key}>
                  <dt>{GLOSSARY[key][0]}</dt>
                  <dd>{GLOSSARY[key][1]}</dd>
                </div>
              ))}
            </dl>
          </section>
        ))}
        <p className="footnote">
          MixIsoBench {config.version}
          {runtime.python ? `, Python ${runtime.python}` : ""}
          {runtime.mode === "page" ? " on the page thread (this viewer blocks web workers, so the page pauses during each fit)" : ""}.{" "}
          <a href={config.repository} target="_blank" rel="noopener noreferrer">Source and workflow list</a>
        </p>
      </div>
    </div>
  );
}
