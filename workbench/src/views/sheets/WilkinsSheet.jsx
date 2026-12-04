import { useEffect, useMemo, useState } from "react";
import { Chem } from "../../charts/MathText.jsx";
import { Callout, Disclosure } from "../../shared/ui.jsx";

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

// The content of the dialog "Wilkins DSBET: fit and pairing options": the assessment of the two pure-component
// isotherms, the evidence for the site pairing and the selection that follows from them (Wilkins et al., SI Figs. S3 and S4).
// Python makes the selection (``evaluate``). This file only shows the inputs and the answer.
export default function WilkinsSheet({ inputs, onChange, names, evaluate, runtime, onSave, info, temperature, onTemperature, onApply, onData }) {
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
  const hasCalibration = Object.entries(info?.calibration || {}).some(([t, count]) => Math.abs(Number(t) - Number(temperature)) <= 1e-5 && count > 0);
  const pureReady = result?.components.every((c) => c.selected_model);
  const canApply = !!(info?.labels.material && temperature && pureReady && result.stage !== "exhausted");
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

  const rejected = inputs.rejected_pairings;
  const comparisonSummary = [rejected.length ? `Rejected: ${rejected.join(", ")}` : "", inputs.accepted_pairing ? `Accepted: ${inputs.accepted_pairing}` : ""].filter(Boolean).join("; ") || "Optional";

  return (
    <div className="wilkins">
      <p className="wilkins-lead">Run the workflow <code>Wilkins_selected</code> to compare pure-component fits by AICc. Record an assessment here to use a specific pure-component fit or site pairing at one temperature. <a href={FIGURES + "#page=20"} target="_blank" rel="noreferrer">Wilkins et al., SI Figs. S3–S4</a></p>
      <section className="wilkins-part" aria-labelledby="wilkins-pure-title">
        <h3 id="wilkins-pure-title" className="wilkins-title">Pure-component isotherms</h3>
        {info?.temperatures.length > 0 && <div className="wilkins-fields">
          <Field label="Pure-component fit temperature (K)" value={temperature} onChange={onTemperature}
            options={info.temperatures.map((t) => [String(t), String(t)])} />
        </div>}
        <div className="wilkins-gases">
          {request.components.map((component, i) => {
            const { isotherm_type: type, fit_stage: stage } = component;
            return (
              <fieldset key={i} className="wilkins-gas">
                <legend><Chem text={component.name} /></legend>
                <div className="wilkins-fields">
                  <Field label="Isotherm shape" value={type} options={TYPES}
                    onChange={(next) => changeComponent(i, { ...blankComponent(), isotherm_type: next })} />
                  <Field label="Pure-component fit" value={stage} options={FITS} disabled={type === "unknown"}
                    onChange={(next) => changeComponent(i, { isotherm_type: type, fit_stage: next })} />
                  {stage === "single_ok" && (type === "II" || type === "III") ? (
                    <Field label="Accepted single-site fit" value={component.single_model || ""}
                      options={[["", "Choose model"], ["BET", "BET"], ["GAB", "GAB"], ["AL", "Anti-Langmuir"]]}
                      onChange={(next) => changeComponent(i, { isotherm_type: type, fit_stage: stage, ...(next ? { single_model: next } : {}) })} />
                  ) : null}
                </div>
                {result ? <p className="wilkins-next">{result.components[i].next_action}</p> : null}
              </fieldset>
            );
          })}
        </div>
      </section>
      <section className="wilkins-part" aria-labelledby="wilkins-pairing-title">
        <h3 id="wilkins-pairing-title" className="wilkins-title">Site pairing</h3>
        <div className="wilkins-fields">
          <Field label="Evidence for coadsorption" value={inputs.evidence}
            options={[["none", "No prior information"], ["expected", "Physical expectation"], ["observed", "Binary measurements"]]}
            onChange={(evidence) => changeBasis({ evidence, coadsorption: evidence === "none" ? "unknown" : inputs.coadsorption })} />
          <Field label="Coadsorption behavior" value={inputs.coadsorption} disabled={inputs.evidence === "none"}
            options={[["unknown", "Undetermined"], ["near_ideal", "Near-ideal"], ["nonideal", "Nonideal"]]}
            onChange={(coadsorption) => changeBasis({ coadsorption })} />
        </div>
        {eligible.length > 0 && inputs.evidence !== "none" ? (
          <Disclosure id="wilkins-comparison" label="Record a comparison of pairings" summary={comparisonSummary}>
            <div className="wilkins-fields wilkins-compare">
              <div className="wilkins-options" role="group" aria-labelledby="wilkins-rejected-label">
                <span className="wilkins-options-label" id="wilkins-rejected-label">Rejected after comparison</span>
                {eligible.map((id) => (
                  <label key={id} className="wilkins-option">
                    <input type="checkbox" checked={inputs.rejected_pairings.includes(id)}
                      onChange={(e) => changeRejection(id, e.target.checked)} />{PAIRINGS[id]}
                  </label>
                ))}
              </div>
              <Field label="Accepted after comparison" value={inputs.accepted_pairing || ""}
                options={[["", "Undecided"], ...eligible.filter((id) => !inputs.rejected_pairings.includes(id)).map((id) => [id, PAIRINGS[id]])]}
                onChange={(id) => onChange({ ...inputs, accepted_pairing: id || null })} />
            </div>
          </Disclosure>
        ) : null}
      </section>
      <section className="wilkins-selection" aria-labelledby="wilkins-result-title" aria-live="polite">
        <h3 className="wilkins-title" id="wilkins-result-title">Selection</h3>
        {error ? <Callout tone="bad">{error}</Callout> : !runtime.ready ? <p>{runtime.text}</p> : !result ? <p>Updating selection…</p> : (
          <>
            <p className="wilkins-answer">{result.next_action}</p>
            {result.eligible_pairings.length ? <p>Applicable pairings: {result.eligible_pairings.map((p) => PAIRINGS[p]).join(", ")}.</p> : null}
            {result.used_binary_data ? <p>Keep the data points used for this decision separate from the binary data points used for scoring.</p> : null}
            {hasCalibration && result.stage === "pairing" && <p>The calibration loadings at {temperature} K can select among the eligible pairings.</p>}
            {info ? <>
              {!info.labels.material ? <p>The pure-component tables need a material name to attach a temperature-specific selection.</p> : null}
              {!hasCalibration && result.stage === "pairing" && !result.first_pairing && !result.accepted_pairing && result.remaining_pairings.length > 1 && <p>The prediction will report the range of the eligible pairings. Separate binary calibration can select one pairing.</p>}
            </> : null}
            <div className="wilkins-actions">
              {info ? <button type="button" id="apply-wilkins" className="button primary" disabled={!canApply}
                onClick={() => onApply(request)}>Use in mixture predictions{temperature ? ` at ${temperature} K` : ""}</button>
                : <button type="button" className="button primary" onClick={onData}>Load pure-component isotherms</button>}
              <button type="button" className="text-button"
                onClick={() => onSave("wilkins_selection.json", JSON.stringify({ inputs: request, decision: result }, null, 2))}>
                Download decision record
              </button>
            </div>
          </>
        )}
      </section>
    </div>
  );
}
