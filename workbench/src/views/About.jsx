import { useEffect } from "react";

const DEFINITIONS = [
  ["Units", "Fugacity and pressure in bar, absolute loading in mol/kg, temperature in K. Ideal gas: f1 = y1 P, f2 = (1 − y1) P."],
  ["Workflow", "A pure-isotherm fit, a mixing rule and, where needed, a binary calibration."],
  ["Pure-fit NRMSE", "RMS deviation between the pure data and the workflow with the other gas absent, divided by the largest pure loading."],
  ["Negative eigenvalue", "The symmetric part of ∂n_i/∂ln f_j has a negative eigenvalue. Tested by central differences at every second grid node."],
  ["Outside pure range", "The prediction uses a pure fugacity outside the measured range of that gas."],
  ["Consensus", "Median over model forms of the median over the admitted workflows of each form. One vote per form."],
  ["Spread", "Half the difference between the 84th and 16th percentile of the form medians, in percent of the consensus."],
  ["Distance", "Mean over the grid of the two component deviations from the consensus."],
  ["Ranking", "MAPE and MAE on the reference states that all compared workflows support. The rank uses the mean of the two components."],
  ["Component order", "The EES and generalized Langmuir workflows treat components 1 and 2 differently."],
];

export default function About({ config, runtime, onClose }) {
  useEffect(() => {
    const onKey = (event) => event.key === "Escape" && onClose();
    window.addEventListener("keydown", onKey);
    return () => window.removeEventListener("keydown", onKey);
  }, [onClose]);
  return (
    <div className="sheet-backdrop" onClick={(e) => e.target === e.currentTarget && onClose()}>
      <div className="sheet" role="dialog" aria-modal="true" aria-label="About this workbench">
        <div className="sheet-head">
          <h2>About this workbench</h2>
          <button type="button" className="text-button" onClick={onClose}>Close</button>
        </div>
        <p>
          The page runs the MixIsoBench package in this browser tab. The fits and scores are those of <code>mixisobench predict</code>. Your tables stay in the browser.
        </p>
        <dl className="defs">
          {DEFINITIONS.map(([term, text]) => (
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
