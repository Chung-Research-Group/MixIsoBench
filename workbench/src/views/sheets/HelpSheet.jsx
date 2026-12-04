import DATA_ENTRIES from "../../help/glossary-data.js";
import { GLOSSARY } from "../../help/glossary.js";
import { Sheet } from "../../shared/ui.jsx";

// The Help sheet lists the entries below the view that uses them. An entry with no place here goes to
// Data if it is in glossary-data.js, and to General if not, so that the sheet shows each entry.
const GROUPS = [
  ["Data", ["example", "dashed", "purefit", "tref", "othertemps", "grid", "binary", "areas", "cli", "composer", "composed"]],
  ["Screening", ["screen", "nrmse", "limit", "eigenvalue", "symmetry", "outside", "passed", "heat", "energy"]],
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

export default function HelpSheet({ config, runtime, onClose, onGuide }) {
  return (
    <Sheet id="help" title="Help" onClose={onClose}>
      <p className="help-intro">
        The page runs the MixIsoBench package in this browser tab. The fits and error metrics are those of <code>mixisobench predict</code>. Your tables stay in the browser. Screening uses the pure-component isotherms only. The stability test excludes a workflow whose calculation fails or whose Jacobian matrix has a negative eigenvalue. The optional symmetry test also excludes a workflow whose Jacobian matrix does not have the symmetry that the Gibbs adsorption equation requires.
        {onGuide ? <>{" "}<button type="button" className="text-button" id="help-consistency" onClick={onGuide}>Thermodynamic consistency of the models</button> explains these tests.</> : null}{" "}
        Click a word with a dotted line on the page to read its entry.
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
    </Sheet>
  );
}
