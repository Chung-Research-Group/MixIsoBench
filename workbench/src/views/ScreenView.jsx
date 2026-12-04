import { useEffect, useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, pct, screenReason, shortForm } from "../shared/format.js";
import { RowPick, SortTh, pctValue, sortRows, useKeepInView, useSort } from "../shared/table.jsx";
import { Callout, Disclosure, ModelLink, NumberField, PageHead, Panel, Segmented, Switch, Tag, Term } from "../shared/ui.jsx";

// The Screening view: which workflows the tests retain, and the pure-component fit of the selected workflow.
//   report, across   the results at the selected temperature, and of all temperatures (null for one temperature)
//   names            the names of the two gases
//   wf, onWorkflow   the selected workflow (a row of the table) and its setter
//   onExplore        open the maps of a workflow in the Explore section
//   screen, onScreen the limits (factor, floor, nrmse_limit, gibbs_check, composed_votes) and their setter
//   overrides, onOverride, onResetOverrides   the manual choices of the Use check boxes
//   onDownloadParameters   download the fit parameters of all workflows
//   onGuide          open the dialog that explains the tests

// An energy in kJ/mol with one decimal and a true minus sign.
const kj = (v) => v.toFixed(1).replace("-", "−");

// The table shows the primary columns or all columns. The page keeps the choice until it is loaded again.
let allColumns = false;

export default function ScreenView({ report, across, names, wf, onWorkflow, onExplore, screen, onScreen, overrides, onOverride, onResetOverrides, onDownloadParameters, onGuide }) {
  const [log, setLog] = useState(true);
  const [all, setAll] = useState(allColumns);
  const [show, setShow] = useState("all");
  const [sort, onSort] = useSort(["order", 1]);
  const box = useKeepInView(wf);
  const total = report.table.length;
  const retained = report.table.filter((t) => t.retained).length;
  const excluded = total - retained;
  const current = report.table.find((t) => t.workflow === wf) || report.table[0];
  const w = report.workflows.indexOf(current.workflow);
  const passed = across ? Object.fromEntries(across.workflows.map((row) => [row.workflow, row.n_retained])) : null;
  const manual = Object.keys(overrides).length;
  const fit = report.temperature_fit;
  const order = new Map(report.table.map((t, i) => [t.workflow, i]));
  const value = { order: (t) => order.get(t.workflow), n1: (t) => t.nrmse[0], n2: (t) => t.nrmse[1] }[sort[0]];
  // The filter is of use only if the table has retained and excluded workflows. Without them, it goes back to all rows.
  const mixed = retained > 0 && excluded > 0;
  const filter = mixed ? show : "all";
  useEffect(() => {
    if (!mixed) setShow("all");
  }, [mixed]);
  const rows = sortRows(report.table, value, sort[1]).filter((t) => filter === "all" || (filter === "in") === t.retained);
  const nAsym = report.table.filter((t) => t.n_asymmetric > 0).length;
  const nComposed = report.table.filter((t) => t.composed).length;
  const summary = [
    screen.nrmse_limit ? `NRMSE limit on (factor ${screen.factor}, floor ${screen.floor}%)` : "NRMSE limit off",
    `symmetry test ${screen.gibbs_check ? "on" : "off"}`,
    nComposed && screen.composed_votes ? "composed workflows in the consensus" : "",
    manual ? `${manual} manual ${manual > 1 ? "choices" : "choice"}` : "",
  ].filter(Boolean).join(", ");

  return (
    <div className="view stack tables-view">
      <PageHead
        title="Screening"
        lead={
          <>
            Screening uses the pure-component isotherms only: the <Term id="stability">stability test</Term>, and the optional <Term id="symmetry">symmetry test</Term>, decide which workflows enter the consensus.{" "}
            {onGuide ? <button type="button" className="text-button" id="consistency-guide-open" aria-haspopup="dialog" onClick={onGuide}>How the tests work</button> : null}
          </>
        }
        actions={
          onDownloadParameters ? (
            <span className="tables-downloads" role="group" aria-label="Download">
              <span aria-hidden="true">Download</span>
              <button type="button" className="text-button" id="fit-parameters" title="The fitted parameters of every workflow, as JSON" onClick={onDownloadParameters}>Fit parameters (JSON)</button>
            </span>
          ) : null
        }
      />

      {retained ? null : (
        <Callout id="screen-none" tone="warn" title="No workflow is retained, so there is no consensus.">
          Change a limit in Limits, or set the Use check box of a workflow.
        </Callout>
      )}

      <Panel
        id="screen-panel"
        flush
        title={<span id="screen-count">{retained} of {total} workflows retained{across ? ` at ${report.temperature} K` : ""}</span>}
        note="Select a row to see its pure-component fit."
        actions={
          <>
            {mixed ? (
              <Segmented
                small
                label="Rows of the table"
                value={filter}
                onChange={setShow}
                options={[{ value: "all", label: `All ${total}` }, { value: "in", label: `Retained ${retained}` }, { value: "out", label: `Excluded ${excluded}` }]}
              />
            ) : null}
            <Switch
              id="screen-details"
              label="All columns"
              checked={all}
              onChange={(on) => {
                allColumns = on;
                setAll(on);
              }}
            />
          </>
        }
      >
        <div className="table-wrap" ref={box}>
          {/* With the primary columns, the model has its own column (below the workflow ID on a narrow screen). With all columns, it is below the workflow ID. */}
          <table className={"grid-table result-table" + (all ? " all-columns" : "")} id="screen-table">
            <thead>
              <tr>
                <th rowSpan={2} className="col-use"><Term id="usebox">Use</Term></th>
                <SortTh id="order" sort={sort} onSort={onSort} className="col-wf" rowSpan={2} label="Workflow, in the order of the list">Workflow</SortTh>
                {all ? null : <th rowSpan={2} className="col-form">Model</th>}
                <th colSpan={2} className="group">
                  <span><Term id="nrmse"><span className="tables-wide">Pure-component fit </span>NRMSE</Term> (%)</span>
                </th>
                {all ? <th rowSpan={2} className="num"><Term id="outside">Outside pure-component range</Term></th> : null}
                {all ? <th rowSpan={2} className="num"><Term id="symmetry">Not symmetric</Term></th> : null}
                {all && across ? <th rowSpan={2} className="num"><Term id="passed">Temperatures passed</Term></th> : null}
                {all && fit === "sites" ? <th rowSpan={2}><Term id="energy">ΔU</Term> (kJ/mol)</th> : null}
                {all && fit === "heat" ? <th rowSpan={2}><Term id="heat" note={`Reference temperature of this run: ${report.reference_temperature} K.`}>ΔH</Term> (kJ/mol)</th> : null}
                <th rowSpan={2}><Term id="screen">Result</Term></th>
              </tr>
              <tr>
                <SortTh id="n1" sort={sort} onSort={onSort} label={`Sort by the NRMSE of ${names[0]}`}><Chem text={names[0]} /></SortTh>
                <SortTh id="n2" sort={sort} onSort={onSort} label={`Sort by the NRMSE of ${names[1]}`}><Chem text={names[1]} /></SortTh>
              </tr>
            </thead>
            <tbody>
              {rows.map((t) => (
                <tr key={t.workflow} className={t.workflow === current.workflow ? "is-current" : ""} title={t.reasons.join("; ") || undefined} onClick={(e) => e.target.tagName !== "INPUT" && onWorkflow(t.workflow)}>
                  <td className="col-use">
                    <input type="checkbox" checked={t.retained} aria-label={`Use ${t.workflow}`} onChange={(e) => onOverride(t.workflow, e.target.checked)} />
                  </td>
                  <td className="col-wf">
                    <span className="wf-line">
                      <RowPick id={t.workflow} />
                      {t.workflow === report.representative ? <Tag kind="rep"><Term id="representative">representative</Term></Tag> : t.composed ? <Tag><Term id="composed">composed</Term></Tag> : null}
                    </span>
                    {t.workflow === "Wilkins_selected" && report.wilkins_choice?.wilkins_pure_models && <small className="wf-family">
                      {[report.wilkins_choice.wilkins_pure_models, report.wilkins_choice.wilkins_pure_basis, report.wilkins_choice.wilkins_pairing, report.wilkins_choice.wilkins_selection_basis].filter(Boolean).map((x) => String(x).replaceAll("_", " ")).join(", ")}
                    </small>}
                    <span className="wf-family wf-form-inline"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></span>
                  </td>
                  {all ? null : <td className="wf-form col-form"><ModelLink origin={t.origin}>{shortForm(t.form)}</ModelLink></td>}
                  <td className="num">{pctValue(t.nrmse[0])}</td>
                  <td className="num">{pctValue(t.nrmse[1])}</td>
                  {all ? <td className="num">{t.n_extrapolated} / {t.n_states}</td> : null}
                  {all ? <td className="num" title={t.max_asymmetry != null ? `Largest |J12 − J21| / max |J|: ${t.max_asymmetry.toExponential(1)}` : undefined}>{t.n_asymmetric} / {t.n_checked}</td> : null}
                  {all && across ? <td className="num">{passed[t.workflow]} / {across.temperatures.length}</td> : null}
                  {all && fit === "sites" ? <td className="energy">{t.energy ? <Chem text={t.energy.map((sites, c) => `${names[c]} ${sites.map(kj).join(", ")}`).join("; ")} /> : "–"}</td> : null}
                  {all && fit === "heat" ? <td className="energy">{t.heat ? <Chem text={t.heat.delta_h.map((v, c) => `${names[c]} ${kj(v)}`).join("; ")} /> : "–"}</td> : null}
                  <td className="verdict">
                    <Tag kind={t.retained ? "ok" : "out"}>{t.retained ? "retained" : "excluded"}</Tag>
                    {screenReason(t) ? <span className="reason">{screenReason(t)}</span> : null}
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        {/* The options that few people change. Each change screens the workflows again at once. */}
        <div className="tables-foot">
          <Disclosure id="screen-limits" label="Limits" summary={summary}>
            <div className="limit-item">
              <Switch id="screen-nrmse-limit" label={<>Exclude a workflow above the <Term id="limit">NRMSE limit</Term></>} checked={!!screen.nrmse_limit} onChange={(on) => onScreen({ nrmse_limit: on })} />
              <div className="limit-fields">
                <NumberField label="Factor" value={screen.factor} min={0} step={0.5} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ factor: parseFloat(v) })} width={84} />
                <NumberField label="Floor (%)" value={screen.floor} min={0} step={0.25} onCommit={(v) => parseFloat(v) >= 0 && onScreen({ floor: parseFloat(v) })} width={84} />
              </div>
              <p className="limit-note" id="screen-limit-line">
                {fin(report.best_nrmse) ? (
                  <>
                    The best NRMSE of the pure-component fit is {pct(report.best_nrmse)}. Limit = max({report.factor} × {pct(report.best_nrmse)}, {pct(report.floor)}) = <b>{pct(report.limit)}</b>.
                    {report.nrmse_limit ? "" : " The limit is off: it excludes no workflow."}
                  </>
                ) : (
                  "No workflow has a pure-component fit, so screening has no limit."
                )}
              </p>
            </div>
            <div className="limit-item">
              <Switch id="screen-gibbs" label={<>Exclude a workflow that fails the <Term id="symmetry">symmetry test</Term></>} checked={!!screen.gibbs_check} onChange={(on) => onScreen({ gibbs_check: on })} />
              <p className="limit-note" id="screen-symmetry-line">
                {nAsym} of {total} workflows fail the symmetry test at one tested grid point or more.{screen.gibbs_check ? "" : " The test is off: it excludes no workflow."}
              </p>
            </div>
            {nComposed ? (
              <div className="limit-item">
                <Switch id="screen-composed-votes" label={<><Term id="composed">Composed workflows</Term> enter the consensus</>} checked={!!screen.composed_votes} onChange={(on) => onScreen({ composed_votes: on })} />
              </div>
            ) : null}
            {manual ? (
              <div className="limit-item limit-reset">
                <p className="limit-note">{manual} {manual > 1 ? "workflows have" : "workflow has"} a manual choice in the Use column.</p>
                <button type="button" className="button" id="screen-reset" onClick={onResetOverrides}>Reset manual choices</button>
              </div>
            ) : null}
          </Disclosure>
        </div>
      </Panel>

      {/* The selected row of the table. */}
      <Panel
        id="screen-selected"
        title={<>Selected workflow: {current.workflow}</>}
        note={shortForm(current.form)}
        actions={onExplore ? <button type="button" className="button" id="screen-explore" onClick={() => onExplore(current.workflow)}>Explore this workflow</button> : null}
      >
        <div className="tables-subhead">
          <h3 className="tables-subtitle">Pure-component fit</h3>
          <Segmented small label="Axes" value={log ? "log" : "lin"} onChange={(v) => setLog(v === "log")} options={[{ value: "log", label: "Log" }, { value: "lin", label: "Linear" }]} />
        </div>
        <div className="cols2">
          {report.pure.map((p, c) => (
            <LineChart
              key={c}
              title={`${names[c]}, NRMSE ${pct(current.nrmse[c])}`}
              xlabel="Fugacity (bar)"
              ylabel="Loading (mol/kg)"
              xlog={log}
              ylog={log}
              legendAt="br"
              series={[
                { label: "Workflow", color: c ? COLORS.c2 : COLORS.c1, x: p.curve_f, y: p.curve[w], width: 2.4 },
                { label: "Pure-component data", color: COLORS.ref, x: p.f, y: p.q, points: true },
              ]}
            />
          ))}
        </div>
      </Panel>
    </div>
  );
}
