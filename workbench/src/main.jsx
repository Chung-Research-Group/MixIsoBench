import { Component } from "react";
import { createRoot } from "react-dom/client";
import App from "./App.jsx";
// The first five files hold the styles from before the three-step layout. The files after them hold the styles of
// the new layout, one file for each area of the page. A later file wins over an earlier file.
import "./styles/base.css";
import "./styles/data.css";
import "./styles/results.css";
import "./styles/shell.css";
import "./styles/charts.css";
import "./styles/primitives.css";
import "./styles/frame.css";
import "./styles/start.css";
import "./styles/step-data.css";
import "./styles/picker.css";
import "./styles/run.css";
import "./styles/overview.css";
import "./styles/consensus.css";
import "./styles/tables.css";
import "./styles/explore.css";
import "./styles/help.css";

// Show a message instead of an empty page if something fails.
class Boundary extends Component {
  constructor(props) {
    super(props);
    this.state = { error: null };
  }

  static getDerivedStateFromError(error) {
    return { error };
  }

  render() {
    if (!this.state.error) return this.props.children;
    return (
      <main className="content">
        <div className="alert alert-error" id="crash" role="alert">
          <p className="alert-title">The workbench stopped</p>
          <p>{String(this.state.error.message || this.state.error)}</p>
          <p>Reload the page to start again. The page does not keep your tables, so load them again after the reload.</p>
          <button type="button" className="button" onClick={() => window.location.reload()}>Reload the page</button>
        </div>
      </main>
    );
  }
}

const root = document.getElementById("root");
let config = null;
try {
  config = JSON.parse(document.getElementById("mixisobench-config").textContent);
} catch (err) {
  root.textContent = "This file is the page template. Run `mixisobench app` to write the workbench.";
}
if (config)
  createRoot(root).render(
    <Boundary>
      <App config={config} />
    </Boundary>,
  );
