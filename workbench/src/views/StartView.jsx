import { Callout, PageHead, Panel } from "../shared/ui.jsx";

// The start view: what the page does, the examples and the way to your own data.
// The logo in the top bar opens this view.
//   examples   the bundled examples: { id, title, source, url, note, files, temperature_fit }
//   example    the id of the loaded example, or null
//   info       the loaded data (session.info), or null
//   hasResults true after a run
//   onExample  load an example (the page then opens step 1)
//   onGo       open a view: "data", "models", "overview", ...
//   onClear    remove the loaded tables
//   onHelp, onGuide   open the Help sheet and the Thermodynamic consistency sheet
export default function StartView({ config, examples, example, info, hasResults, runtime, onExample, onGo, onClear, onHelp, onGuide }) {
  return (
    <div className="view stack start-view">
      <PageHead title="Predict binary adsorption from pure-component isotherms" lead="MixIsoBench fits many mixture models to the pure-component isotherms of two gases, screens them and shows where they agree." />
      {info ? (
        <Callout id="start-continue" tone="ok" title={`Loaded: ${info.labels.material ? info.labels.material + ", " : ""}${info.labels.component_1} and ${info.labels.component_2}`} action={{ label: hasResults ? "Open the results" : "Continue", onClick: () => onGo(hasResults ? "overview" : "data") }}>
          <button type="button" className="text-button" id="start-clear" onClick={onClear}>Remove these data</button>
        </Callout>
      ) : null}
      <div className="cols2">
        <Panel id="start-examples" title="Start with an example">
          <ul className="start-examples">
            {examples.map((e) => (
              <li key={e.id}>
                <button type="button" className="button" data-example={e.id} aria-pressed={example === e.id} onClick={() => onExample(e.id)}>{e.title}</button>
              </li>
            ))}
          </ul>
        </Panel>
        <Panel id="start-own" title="Use your own data">
          <p>Two pure-component isotherms as CSV or AIF files. Binary data are optional.</p>
          <button type="button" className="button primary" id="start-data" onClick={() => onGo("data")}>Load my data</button>
        </Panel>
      </div>
      <p className="footnote">
        MixIsoBench {config.version}.{" "}
        <button type="button" className="text-button" id="start-help" onClick={onHelp}>Help</button>{" "}
        <button type="button" className="text-button" id="start-consistency" aria-haspopup="dialog" onClick={onGuide}>How the screening tests work</button>
      </p>
    </div>
  );
}
