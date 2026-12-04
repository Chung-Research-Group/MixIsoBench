import { pct } from "../shared/format.js";
import { Callout, PageHead, Panel, Stat, Stats } from "../shared/ui.jsx";

// The first view of the results: the answer in short, and the way to each detail.
//   report     the results at the selected temperature (see ConsensusView for its fields)
//   across     the results of all temperatures, or null for one temperature
//   bench      the comparison with the binary data (ranking), or null without a Binary data table
//   info       the loaded data (session.info)
//   names      the names of the two gases
//   wf, onWorkflow   the selected workflow and its setter
//   onGo       open a view: "consensus", "screen", "ranking", "surface", "diagrams", "models"
//   onOpenSurface   open the maps of "consensus", "calibrated" or a workflow
//   onDownloadStates   download the table of the points to measure
//   gridLog, showBand, onShowBand, refs   as in the other results views
export default function OverviewView({ report, across, bench, info, names, wf, onWorkflow, onGo, onOpenSurface, onDownloadStates, gridLog, showBand, onShowBand, refs }) {
  const retained = report.table.filter((t) => t.retained).length;
  const spread = report.spread_summary;
  return (
    <div className="view stack overview-view">
      <PageHead title="Overview" lead="The consensus of the retained models and the width of their band. Agreement between models is not evidence of accuracy." />
      <Stats id="overview-stats">
        <Stat label="Retained workflows" value={`${retained} of ${report.table.length}`} />
        <Stat label="Representative workflow" value={report.representative || "None"} />
        <Stat label="Median spread" value={spread ? pct(spread.median, 1) : "–"} />
      </Stats>
      <Panel id="overview-next" title="Details">
        <div className="view-controls">
          <button type="button" className="button" onClick={() => onGo("consensus")}>Consensus</button>
          <button type="button" className="button" onClick={() => onGo("screen")}>Screening</button>
          <button type="button" className="button" onClick={() => onGo("ranking")}>Ranking</button>
          <button type="button" className="button" onClick={() => onOpenSurface("consensus")}>Maps of the consensus</button>
        </div>
      </Panel>
      {!info.n_states ? <Callout tone="info" title="No binary data">Load a Binary data table in step 1 to rank the workflows against measured loadings.</Callout> : null}
    </div>
  );
}
