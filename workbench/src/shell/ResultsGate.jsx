import { Empty } from "../shared/ui.jsx";

// A results view before a run: what the page waits for, and the next step.
export default function ResultsGate({ runtime, busy, progress, percent, runError, dataError, info, onGo }) {
  const toData = { label: "Go to step 1: Data", onClick: () => onGo("data") };
  const toModels = { label: "Go to step 2: Models", onClick: () => onGo("models") };
  if (runtime.failed) return <Empty tone="error" title="Python did not load">The workbench needs Python for each calculation. The message at the top of the page tells you what to do.</Empty>;
  if (busy) return <Empty title="Calculating" footer={<div className="progress empty-progress"><i style={{ width: `${percent}%` }} /></div>}>{progress.label}</Empty>;
  if (!runtime.ready) return <Empty title="Python is loading" action={toData}>{runtime.text} in this browser tab. You can load your data during this time.</Empty>;
  if (runError) return <Empty tone="error" title="The last run stopped" action={toModels}>{runError}</Empty>;
  if (dataError) return <Empty tone="error" title="The data did not load" action={toData}>{dataError}</Empty>;
  if (!info) return <Empty title="No results yet" action={toData}>Load two pure-component isotherms in step 1. Then select the models in step 2 and press Run.</Empty>;
  return <Empty title="No results yet" action={toModels}>The data are loaded. Select the models in step 2 and press Run.</Empty>;
}
