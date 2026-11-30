import { useEffect, useMemo, useState } from "react";

const FIGURES = "https://ndownloader.figshare.com/files/60275904";
const TYPES = [["unknown", "Unclassified"], ["I", "Type I"], ["II", "Type II"], ["III", "Type III"]];
const FITS = [
  ["unassessed", "Not assessed"],
  ["single_ok", "Single-site fit adequate"],
  ["single_failed", "Single-site fit inadequate"],
  ["dual_ok", "Dual-site fit adequate"],
  ["dual_failed", "Dual-site fit inadequate"],
];
const PAIRINGS = {
  PP: "PP (strong with strong)",
  PN: "PN (strong with weak)",
  EES: "EES (equal-energy sites)",
};

function blankComponent() {
  return { isotherm_type: "unknown", fit_stage: "unassessed" };
}

export function initialWilkinsInputs() {
  return {
    components: [blankComponent(), blankComponent()],
    evidence: "none",
    coadsorption: "unknown",
    rejected_pairings: [],
    accepted_pairing: null,
  };
}

function Field({ label, value, options, onChange, disabled = false }) {
  return (
    <label className="field">
      <span>{label}</span>
      <select value={value} disabled={disabled} onChange={(e) => onChange(e.target.value)}>
        {options.map(([id, title]) => <option key={id} value={id}>{title}</option>)}
      </select>
    </label>
  );
}

export default function WilkinsView({ inputs, onChange, names, evaluate, runtime, onSave }) {
  const [answer, setAnswer] = useState(null);
  const [error, setError] = useState("");
  const name1 = names?.[0] || "Component 1";
  const name2 = names?.[1] || "Component 2";
  const components = useMemo(() => inputs.components.map((component, i) => ({
    ...component, name: i ? name2 : name1,
  })), [inputs.components, name1, name2]);
  const request = useMemo(() => ({ ...inputs, components }), [inputs, components]);

  useEffect(() => {
    if (!runtime.ready) return;
    let current = true;
    setError("");
    evaluate(request)
      .then((result) => { if (current) setAnswer({ request, result }); })
      .catch((err) => { if (current) setError(err.message); });
    return () => { current = false; };
  }, [request, evaluate, runtime.ready]);

  const result = answer?.request === request ? answer.result : null;
  const eligible = answer?.request.components === components ? answer.result.eligible_pairings : [];
  const changeBasis = (patch) => onChange({ ...inputs, ...patch, rejected_pairings: [], accepted_pairing: null });
  const changeComponent = (index, next) => {
    changeBasis({ components: inputs.components.map((value, i) => i === index ? next : value) });
  };
  const changeRejection = (key, reject) => onChange({
    ...inputs,
    rejected_pairings: reject ? [...inputs.rejected_pairings, key] : inputs.rejected_pairings.filter((id) => id !== key),
    accepted_pairing: inputs.accepted_pairing === key ? null : inputs.accepted_pairing,
  });

  return (
    <div className="view stack wilkins-view">
      <header>
        <h1>Wilkins DSBET selection guide</h1>
        <p>Choose a pure isotherm for each gas, then assess how the two gases share adsorption sites.
          The guide uses your assessment of each fit. <a href={FIGURES + "#page=20"} target="_blank" rel="noreferrer">Wilkins et al., SI Figs. S3–S4</a></p>
      </header>
      <section aria-labelledby="wilkins-pure-title">
        <h2 id="wilkins-pure-title" className="row-title">Pure isotherms</h2>
        <div className="cols2">
          {request.components.map((component, i) => {
            const { isotherm_type: type, fit_stage: stage } = component;
            return (
              <fieldset key={i}>
                <legend>{component.name}</legend>
                <div className="view-controls">
                  <Field label="Isotherm shape" value={type} options={TYPES}
                    onChange={(next) => changeComponent(i, { ...blankComponent(), isotherm_type: next })} />
                  <Field label="Pure fit" value={stage} options={FITS} disabled={type === "unknown"}
                    onChange={(next) => changeComponent(i, { isotherm_type: type, fit_stage: next })} />
                  {stage === "single_ok" && (type === "II" || type === "III") ? (
                    <Field label="Accepted single-site fit" value={component.single_model || ""}
                      options={[["", "Choose model"], ["BET", "BET"], ["GAB", "GAB"], ["AL", "Anti-Langmuir"]]}
                      onChange={(next) => changeComponent(i, { isotherm_type: type, fit_stage: stage, ...(next ? { single_model: next } : {}) })} />
                  ) : null}
                </div>
                {result ? <p>{result.components[i].next_action}</p> : null}
              </fieldset>
            );
          })}
        </div>
      </section>
      <section aria-labelledby="wilkins-pairing-title">
        <h2 id="wilkins-pairing-title" className="row-title">Site pairing</h2>
        <div className="view-controls">
          <Field label="Evidence for coadsorption" value={inputs.evidence}
            options={[["none", "No prior information"], ["expected", "Physical expectation"], ["observed", "Binary measurements"]]}
            onChange={(evidence) => changeBasis({ evidence, coadsorption: evidence === "none" ? "unknown" : inputs.coadsorption })} />
          <Field label="Coadsorption behavior" value={inputs.coadsorption} disabled={inputs.evidence === "none"}
            options={[["unknown", "Undetermined"], ["near_ideal", "Near-ideal"], ["nonideal", "Nonideal"]]}
            onChange={(coadsorption) => changeBasis({ coadsorption })} />
        </div>
        {eligible.length > 0 && inputs.evidence !== "none" ? (
          <details className="wilkins-comparison">
            <summary>Record a comparison of pairings</summary>
            <div className="view-controls">
              <div>
                <div className="field">Rejected after comparison</div>
                {eligible.map((id) => (
                  <label key={id} className="wilkins-check">
                    <input type="checkbox" checked={inputs.rejected_pairings.includes(id)}
                      onChange={(e) => changeRejection(id, e.target.checked)} />{PAIRINGS[id]}
                  </label>
                ))}
              </div>
              <Field label="Accepted after comparison" value={inputs.accepted_pairing || ""}
                options={[["", "Undecided"], ...eligible.filter((id) => !inputs.rejected_pairings.includes(id)).map((id) => [id, PAIRINGS[id]])]}
                onChange={(id) => onChange({ ...inputs, accepted_pairing: id || null })} />
            </div>
          </details>
        ) : null}
      </section>
      <section className="score-box wilkins-result" aria-labelledby="wilkins-result-title" aria-live="polite">
        <h2 className="row-title" id="wilkins-result-title">Selection</h2>
        {error ? <p className="error">{error}</p> : !runtime.ready ? <p>{runtime.text}</p> : !result ? <p>Updating selection…</p> : (
          <>
            <p>{result.next_action}</p>
            {result.eligible_pairings.length ? <p>Applicable pairings: {result.eligible_pairings.map((p) => PAIRINGS[p]).join(", ")}.</p> : null}
            {result.eligible_pairings.includes("EES") ? <p>{result.scope}</p> : null}
            {result.used_binary_data ? <p>Reserve independent measurements for validation.</p> : null}
            <button type="button" className="text-button"
              onClick={() => onSave("wilkins_selection.json", JSON.stringify({ inputs: request, decision: result }, null, 2))}>
              Download decision record
            </button>
          </>
        )}
      </section>
    </div>
  );
}
