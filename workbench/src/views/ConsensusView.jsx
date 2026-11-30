import { useState } from "react";
import HeatMap from "../charts/HeatMap.jsx";
import { STOPS } from "../charts/scales.js";
import { fin, num, pct, screenReason } from "../format.js";
import { Segmented, Tag, Term } from "../ui.jsx";

export default function ConsensusView({ report, across, names, wf, onWorkflow, gridLog, onOpenSurface, onDownloadStates }) {
  const [which, setWhich] = useState("spread");
  const r = report;
  const sum = r.spread_summary;
  const forms = Object.keys(r.forms).length;
  const rep = r.representative ? r.table.find((t) => t.workflow === r.representative) : null;
  const ranked = r.table.filter((t) => fin(t.distance)).sort((a, b) => a.distance - b.distance);
  const z = r.consensus[which];
  const flat = z.flat().filter(fin);
  return (
    <div className="view">
      <dl className="score" id="consensus-score">
        <div>
          <dt><Term id="representative">Representative</Term></dt>
          <dd className="score-name">{rep ? rep.workflow : "–"}</dd>
        </div>
        <div>
          <dt><Term id="consensus">Admitted / forms</Term></dt>
          <dd>{r.table.filter((t) => t.admitted).length} <small>/ {forms}</small></dd>
        </div>
        <div>
          <dt><Term id="spread">Median spread</Term></dt>
          <dd>{sum ? pct(sum.median, 1) : "–"}</dd>
        </div>
        <div>
          <dt>Grid below 5% spread</dt>
          <dd>{sum ? pct(100 * sum.fraction_below_5, 0) : "–"}</dd>
        </div>
      </dl>
      <p className="notice">
        <Term id="consensus">Agreement between models is not evidence of accuracy.</Term>
        {forms < 3 ? ` Only ${forms} model form${forms === 1 ? "" : "s"} passed the screen.` : ""}
      </p>
      <div className="view-controls">
        <button type="button" className="button" onClick={() => onOpenSurface("consensus")}>Consensus surface</button>
        {rep ? <button type="button" className="button" onClick={() => onOpenSurface(rep.workflow)}>{rep.workflow} surface</button> : null}
      </div>
      {across ? (
        <>
          <h2 className="row-title"><Term id="passed">Across temperatures</Term></h2>
          <p className="list-caption" id="across-note">
            {across.n_everywhere} of {across.workflows.length} workflows pass the screen at every temperature.
            {across.representative ? (
              <>
                {" "}Closest to the consensus on average:{" "}
                <button type="button" className="text-button" onClick={() => onWorkflow(across.representative)}>{across.representative}</button>
              </>
            ) : null}
          </p>
          <div className="table-wrap">
            <table className="grid-table" id="across-table">
              <thead>
                <tr>
                  <th className="num">T (K)</th>
                  <th className="num">Admitted</th>
                  <th>Representative</th>
                  <th className="num">Median spread</th>
                  <th className="num">Largest spread</th>
                  <th className="num">{wf}: distance</th>
                </tr>
              </thead>
              <tbody>
                {across.reports.map((rep_, i) => {
                  const mine = rep_.table.find((t) => t.workflow === wf);
                  return (
                    <tr key={rep_.temperature} className={i === across.index ? "is-current" : ""} onClick={() => across.onIndex(i)}>
                      <td className="num">{rep_.temperature}</td>
                      <td className="num">{rep_.table.filter((t) => t.admitted).length}</td>
                      <td><span className="wf-label">{rep_.representative || "–"}</span></td>
                      <td className="num">{rep_.spread_summary ? pct(rep_.spread_summary.median, 1) : "–"}</td>
                      <td className="num">{rep_.spread_summary ? pct(rep_.spread_summary.max, 1) : "–"}</td>
                      <td className="num">{mine ? pct(mine.distance) : "–"}{mine && !mine.admitted ? " (excluded)" : ""}</td>
                    </tr>
                  );
                })}
              </tbody>
            </table>
          </div>
        </>
      ) : null}

      <div className="cols2">
        <div>
          <div className="view-controls">
            <h2 className="row-title" style={{ margin: 0 }}><Term id="spread">Spread between forms</Term></h2>
            <Segmented small label="Gas" value={which} onChange={setWhich} options={[{ value: "spread", label: "Both" }, { value: "spread_1", label: names[0] }, { value: "spread_2", label: names[1] }]} />
          </div>
          <HeatMap
            x={r.P}
            y={r.y1}
            z={z}
            xlog={gridLog}
            xlabel="Total pressure (bar)"
            ylabel={`Gas mole fraction of ${names[0]}`}
            stops={STOPS.spread}
            unit="%"
            zmax={Math.min(100, Math.max(5, ...flat))}
            marks={r.suggestions.map((s) => ({ x: s.P, y: s.y1 }))}
          />
        </div>
        <div>
          <h2 className="row-title"><Term id="distance">Distance to consensus</Term></h2>
          <div className="table-wrap" style={{ maxHeight: 330 }}>
            <table className="grid-table" id="distance-table">
              <tbody>
                {ranked.map((t) => (
                  <tr key={t.workflow} className={t.workflow === wf ? "is-current" : ""} onClick={() => onWorkflow(t.workflow)}>
                    <td>
                      <span className="wf-label">{t.workflow}</span>
                    </td>
                    <td className="num">{pct(t.distance)}</td>
                    <td>
                      {t.workflow === r.representative ? <Tag kind="rep">representative</Tag> : <Tag kind={t.admitted ? "ok" : "out"}><Term id="screen" note={screenReason(t) ? `${t.workflow}: ${screenReason(t)}.` : ""}>{t.admitted ? "admitted" : "excluded"}</Term></Tag>}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      </div>

      <div className="view-controls" style={{ marginTop: 18 }}>
        <h2 className="row-title" style={{ margin: 0 }}><Term id="measure">States to measure</Term></h2>
        {r.suggestions.length ? <button type="button" className="button" onClick={onDownloadStates}>Download table</button> : null}
      </div>
      {r.suggestions.length ? (
        <div className="table-wrap">
          <table className="grid-table" id="suggestions">
            <thead>
              <tr>
                {["P (bar)", "y1", `f ${names[0]} (bar)`, `f ${names[1]} (bar)`, "Spread", `${names[0]} (mol/kg)`, `${names[1]} (mol/kg)`].map((head) => (
                  <th key={head} className="num">{head}</th>
                ))}
              </tr>
            </thead>
            <tbody>
              {r.suggestions.map((s, i) => (
                <tr key={i}>
                  <td className="num">{num(s.P)}</td>
                  <td className="num">{num(s.y1)}</td>
                  <td className="num">{num(s.P * s.y1)}</td>
                  <td className="num">{num(s.P * (1 - s.y1))}</td>
                  <td className="num">{pct(s.spread, 1)}</td>
                  <td className="num">{num(s.q1_range[0])} to {num(s.q1_range[1])}</td>
                  <td className="num">{num(s.q2_range[0])} to {num(s.q2_range[1])}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      ) : null}
    </div>
  );
}
