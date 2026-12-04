import { SECTIONS, sectionOf } from "../nav.js";
import { Segmented } from "../shared/ui.jsx";

// The sections of the results in one row, and the temperature of the results on the right.
// ``target`` gives the view that a section opens (the Explore section has two views).
// ``across`` is null for a run at one temperature.
export default function ResultsNav({ view, onGo, target, across, hasBinary }) {
  const current = sectionOf(view);
  return (
    <nav className="results-nav" id="results-nav" aria-label="Results">
      <div className="results-nav-inner">
        <div className="results-sections" id="results-sections">
          {SECTIONS.map((section) => (
            <button
              key={section.id}
              type="button"
              data-section={section.id}
              data-view={target(section.id)}
              className={(current === section.id ? "is-on" : "") + (section.id === "ranking" && !hasBinary ? " is-quiet" : "")}
              aria-current={current === section.id ? "page" : undefined}
              title={section.id === "ranking" && !hasBinary ? "The ranking needs a Binary data table" : undefined}
              onClick={() => onGo(target(section.id))}
            >
              {section.label}
            </button>
          ))}
        </div>
        {across ? (
          <div className="results-temps" id="temperature">
            <span className="results-temps-label" aria-hidden="true">Temperature</span>
            <Segmented label="Temperature" small value={across.index} onChange={across.onIndex} options={across.temperatures.map((t, i) => ({ value: i, label: `${t} K${across.reports[i].measured ? "" : " (fit)"}` }))} />
          </div>
        ) : null}
      </div>
    </nav>
  );
}
