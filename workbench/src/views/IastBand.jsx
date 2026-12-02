import { useState } from "react";
import LineChart from "../charts/LineChart.jsx";
import { COLORS } from "../charts/scales.js";
import { fin, num, screenReason } from "../shared/format.js";
import { Switch, Tag, Term } from "../shared/ui.jsx";

// The grid pressure nearest to 1 bar, in the logarithm of the pressure.
const nearOneBar = (P) => P.reduce((best, p, i) => (Math.abs(Math.log(p)) < Math.abs(Math.log(P[best])) ? i : best), 0);

const plural = (n, word) => `${n} ${word}${n === 1 ? "" : "s"}`;

// The selectivity of one IAST workflow with the consensus band of the selectivity: the counts of grid points inside,
// above and below the band, the median ratio to the consensus, the width of the band, the error at the measured binary
// data points, a chart along the composition and the table as CSV. Experimental papers mostly report IAST alone.
// The switch shows or hides the band in the chart, as in the Surface and Diagrams views. The scores do not change.
export default function IastBand({ report, names, onDownload, onDiagrams, showBand = true, onShowBand }) {
  const r = report;
  const iast = r.iast;
  const list = (iast?.workflows || []).filter((w) => w.S.some((row) => row.some(fin)));
  const [chosen, setChosen] = useState(null);
  const [pi, setPi] = useState(() => nearOneBar(r.P));
  if (!list.length) {
    return (
      <p className="part-note" id="iast-none">
        The analysis has no IAST workflow with a value. Select IAST_DSL or another IAST workflow on the Data view and run again.
      </p>
    );
  }
  const name = list.some((w) => w.workflow === chosen) ? chosen : iast.default || list[0].workflow;
  const e = list.find((w) => w.workflow === name);
  const i = Math.min(pi, r.P.length - 1);
  const sel = r.consensus.selectivity;
  const band = iast.band_factor;
  const hasBand = e.n > 0;
  const step = Math.abs(Math.log(r.P[Math.min(i + 1, r.P.length - 1)] / r.P[Math.max(i - 1, 0)])) / 4;
  const measured = e.at_states.filter((s) => fin(s.S_ref));
  const here = measured.filter((s) => Math.abs(Math.log(s.P / r.P[i])) <= step);
  const series = [
    ...(hasBand && showBand ? [{ label: "Consensus, 16–84%", color: COLORS.ink, band: true, opacity: 0.13, x: r.y1, lo: sel.low[i], hi: sel.high[i] }] : []),
    { label: name, color: COLORS.wf, width: 2.6, x: r.y1, y: e.S[i] },
    ...(hasBand ? [{ label: "Consensus", color: COLORS.ink, dash: "5 4", width: 2, x: r.y1, y: sel.S[i] }] : []),
    ...(here.length ? [{ label: "Measured", color: COLORS.ref, points: true, x: here.map((s) => s.y1), y: here.map((s) => s.S_ref) }] : []),
  ];
  return (
    <>
      <dl className="score iast-score" id="iast-score">
        <div>
          <dt><Term id="iast">Inside the band</Term></dt>
          <dd>{hasBand ? <>{e.inside} <small>of {e.n}</small></> : "–"}</dd>
          <dd className="score-sub">{hasBand ? `grid points; ${e.above} above, ${e.below} below` : "no consensus band"}</dd>
        </div>
        <div>
          <dt><Term id="iast">Band width</Term></dt>
          <dd>{band ? `× ${num(band.median, 3)}` : "–"}</dd>
          <dd className="score-sub">{band ? `median S84/S16; largest × ${num(band.max, 3)}` : "no consensus band"}</dd>
        </div>
        <div>
          <dt>IAST / consensus</dt>
          <dd>{fin(e.ratio_median) ? num(e.ratio_median, 3) : "–"}</dd>
          <dd className="score-sub">median over the grid points</dd>
        </div>
        <div>
          <dt>Binary data points</dt>
          <dd className="score-pair">{fin(e.error_ln) ? <span>IAST {num(e.error_ln, 2)}</span> : "–"}{fin(e.error_ln_consensus) ? <span>consensus {num(e.error_ln_consensus, 2)}</span> : null}</dd>
          <dd className="score-sub">{measured.length ? `mean |ln S error| at ${plural(measured.length, "data point")}` : "no measured selectivity"}</dd>
        </div>
      </dl>
      {e.retained ? null : (
        <p className="notice" id="iast-excluded">
          <Tag kind="out">excluded</Tag> {name} does not pass screening: {screenReason(e)}.
        </p>
      )}
      <div className="view-controls">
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
        {onDownload ? <button type="button" className="button" id="iast-csv" onClick={() => onDownload(name)}>Download table</button> : null}
        {onDiagrams ? <button type="button" className="button" id="iast-diagrams" onClick={() => onDiagrams(name, i)}>Open in Diagrams</button> : null}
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
    </>
  );
}
