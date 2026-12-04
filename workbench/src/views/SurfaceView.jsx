import { useMemo, useState } from "react";
import HeatMap, { MapKey } from "../charts/HeatMap.jsx";
import LineChart from "../charts/LineChart.jsx";
import { COLORS, STOPS } from "../charts/scales.js";
import { Chem } from "../charts/MathText.jsx";
import { fin, halfGap, num, pct, selectivity } from "../shared/format.js";
import { Disclosure, Panel, Segmented, Switch, Term } from "../shared/ui.jsx";

// Text of the status codes of a grid point. Code 1: a prediction from a pure-component fugacity outside the measured range.
const STATUS = ["", "Outside pure-component range", "No prediction", "No prediction", "Selection pending"];
// The legend has the same order in each chart: the selected workflow, the consensus, the other workflows, the reference data.
const ORDER = { workflow: 0, consensus: 1, others: 2, reference: 3 };

// The Maps view of the Explore section. The head of the section (ExploreBar) has the choice of what the view shows:
// a workflow, the consensus or the calibrated consensus (``source``). The parts of the view, in this order:
//   1. the two loading maps, the key of their marks, the readout of the selected grid point and the downloads;
//   2. the cross-sections of the loadings through the selected grid point;
//   3. the selectivity through the selected grid point, with the band switch (closed at first);
//   4. for a run at several temperatures, the loadings against temperature (closed at first).
export default function SurfaceView({ report, across, names, wf, source, pick, onPick, refs, gridLog, showBand = true, onShowBand, onDownload, onDownloadAll }) {
  const [hover, setHover] = useState(null);
  const [bound, setBound] = useState("min");
  const r = report;
  const w = r.workflows.indexOf(wf);
  // The calibrated consensus needs binary data points at this temperature; without them the view shows the consensus.
  const shown = source === "calibrated" && !r.calibrated ? "consensus" : source;
  const calibrated = shown === "calibrated";
  const consensus = shown !== "workflow";
  const ranges = !consensus && wf === "Wilkins_selected" && r.wilkins_ranges?.wilkins_candidates ? r.wilkins_ranges : null;
  const q = ranges ? [ranges[`wilkins_q1_${bound}_mol_kg`], ranges[`wilkins_q2_${bound}_mol_kg`]]
    : calibrated ? [r.calibrated.q1, r.calibrated.q2] : consensus ? [r.consensus.q1, r.consensus.q2] : [r.q1[w], r.q2[w]];
  const status = consensus ? null : r.status[w];
  const negative = consensus ? null : r.negative[w];
  const label = calibrated ? "Calibrated consensus" : consensus ? "Consensus" : wf;
  const [pi, pj] = pick;
  const [hi, hj] = hover || pick;
  const pairingValues = ranges?.wilkins_candidates[hi][hj];
  const inGrid = refs.filter((s) => s.P_bar_abs >= r.P[0] * 0.999 && s.P_bar_abs <= r.P[r.P.length - 1] * 1.001 && s.y1 >= r.y1[0] - 1e-9 && s.y1 <= r.y1[r.y1.length - 1] + 1e-9);
  const retained = r.table.filter((t) => t.retained).map((t) => r.workflows.indexOf(t.workflow));
  const all = [r.q1, r.q2];
  const cons = [r.consensus.q1, r.consensus.q2];
  const dy = halfGap(r.y1, pj);
  const step = Math.abs(Math.log(r.P[Math.min(pi + 1, r.P.length - 1)] / r.P[Math.max(pi - 1, 0)])) / 4;
  const nearP = (p) => Math.abs(Math.log(p / r.P[pi])) <= step;
  const yLabel = `Gas mole fraction of ${names[0]}, y1`;
  const blankAt = (c) => (ranges ? (i, j) => !fin(q[c][i][j]) : status ? (i, j) => status[i][j] >= 2 : null);
  const anyCell = (test) => r.P.some((_, i) => r.y1.some((_, j) => test(i, j)));
  // The key of the maps lists only the marks that the maps show.
  const mapKeys = [
    { kind: "pick", label: "Selected grid point (click a map to move it)" },
    inGrid.length ? { kind: "ring", label: "Binary data point" } : null,
    [0, 1].some((c) => anyCell((i, j) => !fin(q[c][i][j]) || !!blankAt(c)?.(i, j))) ? { kind: "blank", label: "No prediction" } : null,
    negative && anyCell((i, j) => negative[i][j]) ? { kind: "hatch", label: "Negative eigenvalue" } : null,
  ].filter(Boolean);
  // The other retained workflows are thin grey lines. One of them has the legend entry for all.
  const others = (list, at) => list.map((k, n) => ({ label: n ? undefined : "Retained workflows", legendOrder: ORDER.others, color: COLORS.faint, width: 1, x: at.x, y: at.y(k), legend: n === 0 }));

  const section = (c, along) => {
    const xs = along === "P" ? r.P : r.y1;
    const at = (grid) => (along === "P" ? r.P.map((_, i) => grid[i][pj]) : grid[pi]);
    const series = others(retained, { x: xs, y: (k) => at(all[c][k]) });
    series.push({ label: "Consensus", legendOrder: ORDER.consensus, color: COLORS.ink, dash: "5 4", width: 1.8, x: xs, y: at(cons[c]) });
    if (ranges) {
      series.push({ label: "Pairing minimum", legendOrder: ORDER.workflow, color: c ? COLORS.c2 : COLORS.c1, width: 2, x: xs, y: at(ranges[`wilkins_q${c + 1}_min_mol_kg`]) });
      series.push({ label: "Pairing maximum", legendOrder: ORDER.workflow, color: c ? COLORS.c2 : COLORS.c1, width: 2, dash: "6 3", x: xs, y: at(ranges[`wilkins_q${c + 1}_max_mol_kg`]) });
    } else if (!consensus || calibrated) series.push({ label, legendOrder: ORDER.workflow, color: c ? COLORS.c2 : COLORS.c1, width: 2.6, x: xs, y: at(q[c]) });
    const key = `q${c + 1}_ref_mol_kg`;
    const pts = refs.filter((s) => fin(s[key]) && (along === "P" ? Math.abs(s.y1 - r.y1[pj]) <= dy : nearP(s.P_bar_abs)));
    if (pts.length) series.push({ label: "Reference", legendOrder: ORDER.reference, color: COLORS.ref, points: true, x: pts.map((s) => (along === "P" ? s.P_bar_abs : s.y1)), y: pts.map((s) => s[key]) });
    return (
      <LineChart
        key={c + along}
        title={along === "P" ? `${names[c]} at y1 = ${num(r.y1[pj])}` : `${names[c]} at ${num(r.P[pi])} bar`}
        xlabel={along === "P" ? "Total pressure (bar)" : yLabel}
        ylabel="Loading (mol/kg)"
        xlog={along === "P" && gridLog}
        legendAt={along === "P" || c === 0 ? "tl" : "tr"}
        series={series}
      />
    );
  };

  // Selectivity of each retained workflow on the grid, for the thin grey lines.
  const selAll = useMemo(
    () => retained.map((k) => r.q1[k].map((row, i) => row.map((v, j) => selectivity(v, r.q2[k][i][j], r.y1[j])))),
    [r, retained.join(",")],
  );
  const sel = r.consensus.selectivity;
  const calSel = r.calibrated ? r.calibrated.selectivity : null;
  // The selectivity against total pressure at one composition, as the selectivity curves of measured papers, or
  // against composition at one pressure. The consensus line and the grey band are the median of the model medians of
  // the selectivity; the calibrated source adds its band. The thin lines of the workflows can leave the axes: the
  // axes fit the band, the selected line and the binary data points.
  const selSection = (along) => {
    const xs = along === "P" ? r.P : r.y1;
    const at = (grid) => (along === "P" ? r.P.map((_, i) => grid[i][pj]) : grid[pi]);
    const own = calibrated ? at(calSel.S) : !consensus ? at(r.q1[w]).map((v, n) => selectivity(v, at(r.q2[w])[n], along === "P" ? r.y1[pj] : r.y1[n])) : null;
    const series = selAll.map((g, n) => ({ label: n ? undefined : "Retained workflows", legendOrder: ORDER.others, color: COLORS.faint, width: 1, x: xs, y: at(g), legend: n === 0 }));
    if (showBand) series.unshift({ label: "Consensus, 16–84%", legendOrder: ORDER.consensus, color: COLORS.ink, band: true, opacity: 0.13, x: xs, lo: at(sel.low), hi: at(sel.high) });
    if (calibrated) series.unshift({ label: "Calibrated, 16–84%", legendOrder: ORDER.workflow, color: COLORS.cal, band: true, x: xs, lo: at(calSel.low), hi: at(calSel.high) });
    series.push({ label: "Consensus", legendOrder: ORDER.consensus, color: COLORS.ink, dash: "5 4", width: 1.8, x: xs, y: at(sel.S) });
    if (own) series.push({ label, legendOrder: ORDER.workflow, color: calibrated ? COLORS.cal : COLORS.wf, width: 2.6, x: xs, y: own });
    const pts = refs.filter((s) => fin(s.q1_ref_mol_kg) && fin(s.q2_ref_mol_kg) && (along === "P" ? Math.abs(s.y1 - r.y1[pj]) <= dy : nearP(s.P_bar_abs)));
    const ptS = pts.map((s) => selectivity(s.q1_ref_mol_kg, s.q2_ref_mol_kg, s.y1));
    if (pts.length) series.push({ label: "Reference", legendOrder: ORDER.reference, color: COLORS.ref, points: true, x: pts.map((s) => (along === "P" ? s.P_bar_abs : s.y1)), y: ptS });
    const bandValues = [...(showBand ? [...at(sel.low), ...at(sel.high)] : []), ...(calibrated ? [...at(calSel.low), ...at(calSel.high)] : [])];
    const shown_ = [...bandValues, ...at(sel.S), ...(own || []), ...ptS].filter((v) => fin(v) && v > 0);
    const ydomain = shown_.length ? [Math.min(...shown_) / 1.15, Math.max(...shown_) * 1.15] : undefined;
    return (
      <LineChart
        key={"S" + along}
        title={along === "P" ? `Selectivity at y1 = ${num(r.y1[pj])}` : `Selectivity at ${num(r.P[pi])} bar`}
        xlabel={along === "P" ? "Total pressure (bar)" : yLabel}
        ylabel="Selectivity, (x1/x2) / (y1/y2)"
        xlog={along === "P" && gridLog}
        ylog
        ydomain={ydomain}
        legendAt="below"
        series={series}
      />
    );
  };

  // Loading at the selected grid point against temperature. Each temperature has its own fits.
  const T = across ? across.temperatures : [];
  const against = (c) => {
    const key = c ? "q2" : "q1";
    const at = (k) => across.reports.map((rep) => rep[key][k][pi][pj]);
    const everywhere = across.workflows.filter((row) => row.n_retained === T.length).map((row) => r.workflows.indexOf(row.workflow));
    const series = others(everywhere, { x: T, y: at });
    const cons_ = across.reports.map((rep) => rep.consensus[key][pi][pj]);
    series.push({ label: "Consensus", legendOrder: ORDER.consensus, color: COLORS.ink, dash: "5 4", width: 1.8, marker: true, x: T, y: cons_ });
    if (!consensus) series.push({ label: wf, legendOrder: ORDER.workflow, color: c ? COLORS.c2 : COLORS.c1, width: 2.6, marker: true, x: T, y: at(w) });
    return <LineChart key={"T" + c} title={names[c]} xlabel="Temperature (K)" ylabel="Loading (mol/kg)" legendAt="tr" series={series} />;
  };

  // The downloads name what the file contains: the surface that the maps show, or all workflows.
  const fileOf = calibrated ? "the calibrated consensus" : consensus ? "the consensus" : wf;
  const here = `${num(r.y1[pj])} and ${num(r.P[pi])} bar`;

  return (
    <div className="view stack explore-view" id="surface-view">
      <Panel id="surface-panel" title="Loading maps" actions={<Term id="maps">How to read the maps</Term>}>
        {ranges && <div className="view-controls">
          <Segmented label="Site-pairing range" value={bound} onChange={setBound} options={[{ value: "min", label: "Pairing minimum" }, { value: "max", label: "Pairing maximum" }]} />
          <span className="control-note">Each map shows one component’s range across eligible pairings.</span>
        </div>}
        <div className="cols2" id="surface-maps">
          {[0, 1].map((c) => (
            <HeatMap
              key={c}
              title={`${names[c]} ${ranges ? (bound === "min" ? "minimum " : "maximum ") : ""}loading`}
              x={r.P}
              y={r.y1}
              z={q[c]}
              xlog={gridLog}
              xlabel="Total pressure (bar)"
              ylabel={yLabel}
              stops={c ? STOPS.c2 : STOPS.c1}
              zlabel="mol/kg"
              blank={blankAt(c)}
              hatch={negative ? (i, j) => negative[i][j] : null}
              pick={pick}
              onPick={onPick}
              onHover={setHover}
              marks={inGrid.map((s) => ({ x: s.P_bar_abs, y: s.y1 }))}
            />
          ))}
        </div>
        <MapKey keys={mapKeys} className="surface-key" />
        {/* The loadings at the selected grid point, or at the grid point below the pointer. */}
        <div className="readout" id="surface-readout">
          <span className="readout-head">
            {label} at {num(r.P[hi])} bar, y1 = {num(r.y1[hj])}
          </span>
          <dl className="facts">
            {[0, 1].map((c) => <div key={c}><dt><Chem text={names[c]} /></dt><dd>{ranges
              ? `${num(ranges[`wilkins_q${c + 1}_min_mol_kg`][hi][hj], 4)} to ${num(ranges[`wilkins_q${c + 1}_max_mol_kg`][hi][hj], 4)}`
              : num(q[c][hi][hj], 4)} mol/kg</dd></div>)}
            <div><dt><Term id="spread">Spread between models</Term></dt><dd>{pct(r.consensus.spread[hi][hj], 1)}</dd></div>
            {ranges ? <div><dt>Site pairing</dt><dd>Undecided</dd></div> : status && STATUS[status[hi][hj]] ? (
              <div className="state-flag"><dt>Status</dt><dd className={status[hi][hj] === 1 ? "flag-note" : "flag-note flag-none"}>
                {status[hi][hj] === 1 ? <Term id="outside">{STATUS[1]}</Term> : STATUS[status[hi][hj]]}
              </dd></div>
            ) : null}
            {negative && negative[hi][hj] ? <div className="state-flag"><dt>Flag</dt><dd className="flag-note flag-bad">Negative eigenvalue</dd></div> : null}
          </dl>
          {pairingValues && <dl className="facts" aria-label="Predictions by site pairing">
            {Object.entries(JSON.parse(pairingValues)).map(([pair, values]) => <div key={pair}>
              <dt>{pair}</dt><dd>{values ? `${num(values[0], 4)}, ${num(values[1], 4)} mol/kg` : "Outside model range"}</dd>
            </div>)}
          </dl>}
        </div>
        {/* The files: the surface that the maps show and the table of all workflows, at this temperature or at all temperatures. */}
        <div className="explore-downloads" id="surface-downloads" role="group" aria-label="Download">
          <span className="explore-downloads-label">{across ? `Download CSV, ${r.temperature} K` : "Download CSV"}</span>
          <button type="button" className="text-button" id="surface-csv" title={`The loadings of ${fileOf} at each grid point`} onClick={() => onDownload(false)}>{label}</button>
          {onDownloadAll ? <button type="button" className="text-button" id="surface-csv-workflows" title="One table with every analyzed workflow at every grid point" onClick={() => onDownloadAll(false)}>All workflows</button> : null}
          {across ? <span className="explore-downloads-label explore-downloads-next">All temperatures</span> : null}
          {across ? <button type="button" className="text-button" id="surface-csv-all" aria-label={`${label}, all temperatures`} title={`The loadings of ${fileOf} at each grid point, all temperatures`} onClick={() => onDownload(true)}>{label}</button> : null}
          {onDownloadAll && across ? <button type="button" className="text-button" id="surface-csv-workflows-all" aria-label="All workflows, all temperatures" title="One table with every analyzed workflow at every grid point, all temperatures" onClick={() => onDownloadAll(true)}>All workflows</button> : null}
        </div>
      </Panel>

      <Panel id="surface-sections" title={<span id="section-title"><Term id="sections">Cross-sections</Term> at y1 = {here}</span>} note="Loading of each gas against pressure and against composition">
        <div className="cols2" id="section-charts">
          {section(0, "P")}
          {section(1, "P")}
          {section(0, "y")}
          {section(1, "y")}
        </div>
      </Panel>

      <Panel className="explore-fold">
        <Disclosure id="surface-selectivity" label={<span id="selectivity-title">Selectivity at y1 = {here}</span>} summary="Against pressure and against composition">
          <div className="view-controls explore-fold-bar">
            {onShowBand ? <Switch id="surface-band" label="Consensus band" checked={showBand} onChange={onShowBand} /> : null}
            <Term id="selectivity">How to read the selectivity</Term>
          </div>
          <div className="cols2" id="selectivity-sections">
            {selSection("P")}
            {selSection("y")}
          </div>
        </Disclosure>
      </Panel>

      {across ? (
        <Panel className="explore-fold">
          <Disclosure id="surface-temperature" label="Loadings against temperature" summary={`${T.length} temperatures, ${Math.min(...T)} to ${Math.max(...T)} K`}>
            <h3 className="row-title" id="temperature-title">
              <Term id="against">Loading at {num(r.P[pi])} bar, y1 = {num(r.y1[pj])}</Term>
            </h3>
            <div className="cols2" id="temperature-charts">
              {[0, 1].map((c) => against(c))}
            </div>
          </Disclosure>
        </Panel>
      ) : null}
    </div>
  );
}
