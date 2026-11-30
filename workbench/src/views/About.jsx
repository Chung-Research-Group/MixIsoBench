import { useEffect } from "react";
import { GLOSSARY } from "../glossary.js";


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
        <dl className="defs">
          {Object.values(GLOSSARY).map(([term, text]) => (
            <div key={term}>
              <dt>{term}</dt>
              <dd>{text}</dd>
            </div>
          ))}
        </dl>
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
