import LineChart from "../charts/LineChart.jsx";
import { COLORS, COMPARE } from "../charts/scales.js";
import { fin, halfGap, num, selectivity } from "../shared/format.js";
import { Panel, Switch, Term } from "../shared/ui.jsx";

const STYLES = COMPARE;
const fraction = (q1, q2) => (fin(q1) && fin(q2) && q1 + q2 > 0 ? q1 / (q1 + q2) : NaN);

// Reduced spreading pressure of a pure gas, psi = integral of q d ln f, in mol/kg.
// Below the first point the isotherm is taken as linear, so the integral to that point is its loading.
function spreading(f, q) {
  const out = [];
  let sum = fin(q[0]) ? q[0] : NaN;
  out.push(sum);
  for (let k = 1; k < f.length; k += 1) {
    sum += 0.5 * (q[k] + q[k - 1]) * Math.log(f[k] / f[k - 1]);
    out.push(sum);
  }
  return out;
}

// The Diagrams view of the Explore section. It always shows the selected workflow with the lines of the consensus
// (and, in the selectivity charts, of the calibrated consensus if the run has one). The choice of the Maps view
// (workflow, consensus or calibrated consensus) does not change it.
// One row of controls: the pressure and the composition of the selected grid point, the workflows to compare and
// the band switch. Below it: four charts in two columns.
export default function DiagramsView({ report, names, wf, pick, onPick, refs, gridLog, compare, onCompare, showBand = true, onShowBand }) {
  const r = report;
  const [pi, pj] = pick;
  const w = r.workflows.indexOf(wf);
  const step = Math.abs(Math.log(r.P[Math.min(pi + 1, r.P.length - 1)] / r.P[Math.max(pi - 1, 0)])) / 4;
  const near = (list, i) => list.filter((s) => Math.abs(Math.log(s.P_bar_abs / r.P[i])) <= Math.abs(Math.log(r.P[Math.min(i + 1, r.P.length - 1)] / r.P[Math.max(i - 1, 0)])) / 4);
  const both = refs.filter((s) => fin(s.q1_ref_mol_kg) && fin(s.q2_ref_mol_kg));
  const here = both.filter((s) => Math.abs(Math.log(s.P_bar_abs / r.P[pi])) <= step);
  const dy = halfGap(r.y1, pj);
  const shown = compare.filter((k) => r.workflows.includes(k) && k !== wf);

  // One line for each source: the selected workflow, the consensus and the workflows to compare.
  // The symbols are those of the other views: a solid line for the workflow, a black dashed line for the consensus,
  // open green circles for the reference data. Composition and selectivity belong to no single gas, so the workflow
  // line has its own colour here.
  const sources = [
    { label: wf, color: COLORS.wf, width: 2.6, q: [r.q1[w], r.q2[w]] },
    { label: "Consensus", color: COLORS.ink, dash: "5 4", width: 2, q: [r.consensus.q1, r.consensus.q2] },
    ...shown.map((k, n) => ({ label: k, ...STYLES[n % STYLES.length], width: 2, q: [r.q1[r.workflows.indexOf(k)], r.q2[r.workflows.indexOf(k)]] })),
  ];
  const line = (source, x, y) => ({ label: source.label, color: source.color, dash: source.dash, width: source.width, x, y });
  const alongY = (fn) => sources.map((s) => line(s, r.y1, r.y1.map((y, j) => fn(s.q[0][pi][j], s.q[1][pi][j], y))));
  const alongP = (fn) => sources.map((s) => line(s, r.P, r.P.map((_, i) => fn(s.q[0][i][pj], s.q[1][i][pj], r.y1[pj]))));
  const points = (list, x, y) => (list.length ? [{ label: "Reference", color: COLORS.ref, points: true, x: list.map(x), y: list.map(y) }] : []);
  const atY = both.filter((s) => Math.abs(s.y1 - r.y1[pj]) <= dy);

  // Selectivity: the consensus is the median over models of the selectivity of each workflow, not the selectivity of the
  // consensus loadings. The bands are the 16th to 84th percentile of the model medians and, with binary data points,
  // of the calibrated weights.
  const sel = r.consensus.selectivity;
  const cal = r.calibrated ? r.calibrated.selectivity : null;
  const pickAlong = (along, m) => (along === "y" ? m[pi] : r.P.map((_, i) => m[i][pj]));
  const selSeries = (along) => {
    const x = along === "y" ? r.y1 : r.P;
    const fn = along === "y" ? alongY : alongP;
    const lines = fn(selectivity).map((s) => (s.label === "Consensus" ? { ...s, y: pickAlong(along, sel.S) } : s));
    const bands = showBand ? [{ label: "Consensus, 16–84%", color: COLORS.ink, band: true, opacity: 0.13, x, lo: pickAlong(along, sel.low), hi: pickAlong(along, sel.high) }] : [];
    if (cal) {
      bands.push({ label: "Calibrated, 16–84%", color: COLORS.cal, band: true, x, lo: pickAlong(along, cal.low), hi: pickAlong(along, cal.high) });
      lines.splice(2, 0, { label: "Calibrated", color: COLORS.cal, dash: "2 3", width: 2.2, x, y: pickAlong(along, cal.S) });
    }
    return [...bands, ...lines];
  };
  const rest = r.workflows.filter((k) => k !== wf && !shown.includes(k));
  const psi = r.pure.map((p) => spreading(p.curve_f, p.curve[w]));

  const full = shown.length >= STYLES.length;
  const atComposition = (j) => both.some((s) => Math.abs(s.y1 - r.y1[j]) <= halfGap(r.y1, j));

  // The four charts have the same parts in the same order: title, plot, legend in a box below the plot.
  return (
    <div className="view stack explore-view" id="diagrams-view">
      <Panel id="diagram-panel" title={`Diagrams of ${wf}`} note={cal ? "with the consensus and the calibrated consensus" : "with the consensus"}>
        <div className="explore-controls" id="diagram-controls">
          <label className="field field-row">
            <span>Pressure</span>
            <select id="diagram-pressure" value={pi} onChange={(e) => onPick([parseInt(e.target.value, 10), pj])}>
              {r.P.map((p, i) => (
                <option key={i} value={i}>{num(p)} bar{near(both, i).length ? " (binary data points)" : ""}</option>
              ))}
            </select>
          </label>
          <label className="field field-row">
            <span>Composition</span>
            <select id="diagram-composition" value={pj} onChange={(e) => onPick([pi, parseInt(e.target.value, 10)])}>
              {r.y1.map((y, j) => (
                <option key={j} value={j}>y1 = {num(y)}{atComposition(j) ? " (binary data points)" : ""}</option>
              ))}
            </select>
          </label>
          <div className="explore-compare" id="diagram-compared">
            <label className="field field-row">
              <span>Compare with</span>
              <select id="diagram-compare" value="" disabled={full} title={full ? "Remove a workflow to add another one" : undefined} onChange={(e) => e.target.value && onCompare([...shown, e.target.value])}>
                <option value="">Add a workflow</option>
                {rest.map((k) => (
                  <option key={k} value={k}>{k}</option>
                ))}
              </select>
            </label>
            {shown.map((k) => (
              <button key={k} type="button" className="button chip" title="Remove" aria-label={`Remove ${k}`} onClick={() => onCompare(shown.filter((v) => v !== k))}>{k} ×</button>
            ))}
          </div>
          {onShowBand ? <Switch id="diagram-band" label="Consensus band" checked={showBand} onChange={onShowBand} /> : null}
        </div>

        <div className="cols2" id="diagrams">
          <LineChart
            title={<><Term id="composition">Adsorbed-phase composition</Term> at {num(r.P[pi])} bar</>}
            xlabel={`Gas mole fraction of ${names[0]}, y1`}
            ylabel={`Adsorbed mole fraction of ${names[0]}, x1`}
            xdomain={[0, 1]}
            ydomain={[0, 1]}
            legendAt="below"
            series={[{ label: "x1 = y1", legendOrder: 1, color: COLORS.rule, width: 1.1, x: [0, 1], y: [0, 1] }, ...alongY((q1, q2) => fraction(q1, q2)), ...points(here, (s) => s.y1, (s) => fraction(s.q1_ref_mol_kg, s.q2_ref_mol_kg))]}
          />
          <LineChart
            title={<><Term id="selectivity">Selectivity</Term> at {num(r.P[pi])} bar</>}
            xlabel={`Gas mole fraction of ${names[0]}, y1`}
            ylabel={`Selectivity, (x1/x2) / (y1/y2)`}
            xdomain={[0, 1]}
            ylog
            legendAt="below"
            series={[...selSeries("y"), ...points(here, (s) => s.y1, (s) => selectivity(s.q1_ref_mol_kg, s.q2_ref_mol_kg, s.y1))]}
          />
          <LineChart
            title={<><Term id="selectivity">Selectivity</Term> at y1 = {num(r.y1[pj])}</>}
            xlabel="Total pressure (bar)"
            ylabel={`Selectivity, (x1/x2) / (y1/y2)`}
            xlog={gridLog}
            ylog
            legendAt="below"
            series={[...selSeries("P"), ...points(atY, (s) => s.P_bar_abs, (s) => selectivity(s.q1_ref_mol_kg, s.q2_ref_mol_kg, s.y1))]}
          />
          <LineChart
            title={<><Term id="spreading">Spreading pressure</Term> of the pure gases, {wf}</>}
            xlabel="Fugacity (bar)"
            ylabel="Spreading pressure, ψ (mol/kg)"
            xlog
            ylog
            legendAt="below"
            series={r.pure.map((p, c) => ({ label: names[c], color: c ? COLORS.c2 : COLORS.c1, width: 2.4, x: p.curve_f, y: psi[c] }))}
          />
        </div>
      </Panel>
    </div>
  );
}
