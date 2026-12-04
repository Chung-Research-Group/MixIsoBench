import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { fin, num, screenReason } from "../shared/format.js";
import { Callout, Stat, Stats, Switch, Term } from "../shared/ui.jsx";

// The grid pressure nearest to 1 bar, in the logarithm of the pressure.
const nearOneBar = (P) => P.reduce((best, p, i) => (Math.abs(Math.log(p)) < Math.abs(Math.log(P[best])) ? i : best), 0);

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The IAST workflows of a report that have a selectivity, and the workflow that the part shows: the chosen workflow
// if the report has it, else the default of the report. ``entry`` is null if the report has no IAST workflow.
export function iastChoice(report, chosen) {
  const iast = report.iast;
  const list = (iast?.workflows || []).filter((w) => w.S.some((row) => row.some(fin)));
  if (!list.length) return { list, name: null, entry: null };
  const entry = list.find((w) => w.workflow === chosen) || list.find((w) => w.workflow === iast.default) || list[0];
  return { list, name: entry.workflow, entry };
}

// The selectivity of one IAST workflow with the consensus band of the selectivity: the counts of grid points inside,
// above and below the band, the median ratio to the consensus, the width of the band, the error at the measured binary
// data points, a chart along the composition and the table as CSV. Experimental papers mostly report IAST alone.
// The switch shows or hides the band in the chart, as in the Maps and Diagrams views. The key numbers do not change.
// ``chosen`` and ``pressure`` (an index of report.P) with their setters keep the choice in the view that shows
// this part. Without the setters, the part keeps the choice itself.
export default function IastBand({ report, names, chosen, onChosen, pressure, onPressure, onDownload, onDiagrams, showBand = true, onShowBand, onGo }) {
  const r = report;
  const iast = r.iast;
  const [ownChosen, setOwnChosen] = useState(null);
  const [ownPressure, setOwnPressure] = useState(null);
  const setChosen = onChosen || setOwnChosen;
  const setPi = onPressure || setOwnPressure;
  const { list, name, entry: e } = iastChoice(r, onChosen ? chosen : ownChosen);
  if (!e) {
    return (
      <Callout id="iast-none" tone="info" action={onGo ? { label: "Select workflows", onClick: () => onGo("models") } : undefined}>
        <p>This run has no IAST workflow with a value. Select IAST_DSL or another IAST workflow in step 2 (Models) and run again.</p>
      </Callout>
    );
  }
  const pi = onPressure ? pressure : ownPressure;
  const i = Math.min(pi == null ? nearOneBar(r.P) : pi, r.P.length - 1);
  const sel = r.consensus.selectivity;
  const band = iast.band_factor;
  const hasBand = e.n > 0;
  const step = Math.abs(Math.log(r.P[Math.min(i + 1, r.P.length - 1)] / r.P[Math.max(i - 1, 0)])) / 4;
  const measured = e.at_states.filter((s) => fin(s.S_ref));
  // Why screening excludes the workflow. The row of the screening table also knows an exclusion by hand.
  const why = e.retained ? "" : screenReason(r.table.find((t) => t.workflow === name) || e);
  const here = measured.filter((s) => Math.abs(Math.log(s.P / r.P[i])) <= step);
  const series = [
    ...(hasBand && showBand ? [{ label: "Consensus, 16–84%", color: COLORS.ink, band: true, opacity: 0.13, x: r.y1, lo: sel.low[i], hi: sel.high[i] }] : []),
    { label: name, color: COLORS.wf, width: 2.6, x: r.y1, y: e.S[i] },
    ...(hasBand ? [{ label: "Consensus", color: COLORS.ink, dash: "5 4", width: 2, x: r.y1, y: sel.S[i] }] : []),
    ...(here.length ? [{ label: "Measured", color: COLORS.ref, points: true, x: here.map((s) => s.y1), y: here.map((s) => s.S_ref) }] : []),
  ];
  return (
    <>
      <Stats id="iast-score">
        <Stat
          label={<Term id="iast">Inside the band</Term>}
          value={hasBand ? `${e.inside} of ${e.n}` : "–"}
          sub={hasBand ? `grid points; ${e.above} above, ${e.below} below` : "no consensus band"}
        />
        <Stat
          label={<Term id="iast">Band width</Term>}
          value={band ? `× ${num(band.median, 3)}` : "–"}
          sub={band ? `median S84/S16; largest × ${num(band.max, 3)}` : "no consensus band"}
        />
        <Stat label="IAST / consensus" value={fin(e.ratio_median) ? num(e.ratio_median, 3) : "–"} sub="median over the grid points" />
      </Stats>
      {e.retained ? null : (
        <Callout id="iast-excluded" tone="warn">
          <p>{name} is not in the consensus: {why || "screening excludes it"}.</p>
        </Callout>
      )}
      <div className="view-controls consensus-bar">
        <label className="field field-row">
          <span>IAST workflow</span>
          <select id="iast-workflow" value={name} onChange={(ev) => setChosen(ev.target.value)}>
            {list.map((w) => (
              <option key={w.workflow} value={w.workflow}>{w.workflow}{w.fit ? ` (${w.fit})` : ""}</option>
            ))}
          </select>
        </label>
        <label className="field field-row">
          <span>Pressure</span>
          <select id="iast-pressure" value={i} onChange={(ev) => setPi(parseInt(ev.target.value, 10))}>
            {r.P.map((p, k) => (
              <option key={k} value={k}>{num(p)} bar</option>
            ))}
          </select>
        </label>
        {onShowBand && hasBand ? <Switch id="iast-band" label="Consensus band" checked={showBand} onChange={onShowBand} /> : null}
        <span className="consensus-actions">
          {onDownload ? <button type="button" className="button" id="iast-csv" onClick={() => onDownload(name)}>Download table</button> : null}
          {onDiagrams ? <button type="button" className="button" id="iast-diagrams" onClick={() => onDiagrams(name, i)}>Open in Diagrams</button> : null}
        </span>
      </div>
      <LineChart
        title={<><Term id="selectivity">Selectivity</Term> at {num(r.P[i])} bar</>}
        xlabel={`Gas mole fraction of ${names[0]}, y1`}
        ylabel="Selectivity, (x1/x2) / (y1/y2)"
        xdomain={[0, 1]}
        ylog
        legendAt="below"
        series={series}
      />
      {measured.length ? (
        <p className="consensus-line" id="iast-binary">
          Mean |ln S error| at {plural(measured.length, "binary data point")}:{" "}
          {[fin(e.error_ln) ? `${name} ${num(e.error_ln, 2)}` : null, fin(e.error_ln_consensus) ? `consensus ${num(e.error_ln_consensus, 2)}` : null].filter(Boolean).join(", ") || "–"}.
        </p>
      ) : null}
    </>
  );
}
