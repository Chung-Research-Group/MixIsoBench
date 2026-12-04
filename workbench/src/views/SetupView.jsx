import { Empty, PageHead, StepFooter } from "../shared/ui.jsx";
import RunBar from "./setup/RunBar.jsx";
import RunSettings from "./setup/RunSettings.jsx";
import WorkflowPicker from "./setup/WorkflowPicker.jsx";

// Step 2: the models of the run (WorkflowPicker), the conditions of the run (RunSettings) and the Run button (RunBar).
// This file only puts the three parts on the page. Each part has its own file in views/setup/.
export default function SetupView({ session, dataError, picker, settings, run, onGo }) {
  const info = session && session.info;
  // An error of the model-specific inputs leaves no session. The inputs are in RunSettings, so this part stays on
  // the page and the person can remove the input that has the error.
  const modelError = !!dataError && /^(Model parameters|Shared site capacity)/.test(dataError);
  return (
    <div className="view stack data-view setup-view">
      <PageHead step="Step 2 of 3" title="Models" lead="Select the mixture models and the conditions of the run. The default selection needs only the pure-component isotherms." />
      {info ? (
        <>
          <WorkflowPicker session={session} {...picker} />
          <RunSettings session={session} dataError={dataError} {...settings} />
          <RunBar {...run} />
        </>
      ) : modelError ? (
        <RunSettings session={null} dataError={dataError} {...settings} />
      ) : (
        <Empty title="No data yet" action={{ label: "Go to step 1: Data", onClick: () => onGo("data") }}>
          {dataError || "Load two pure-component isotherms in step 1. The list of models comes with the data."}
        </Empty>
      )}
      <StepFooter back={{ id: "to-data", label: "Back: Data", onClick: () => onGo("data") }} />
    </div>
  );
}
