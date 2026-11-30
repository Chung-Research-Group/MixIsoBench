import { Component } from "react";
import { createRoot } from "react-dom/client";
import App from "./App.jsx";
import "./styles.css";
import "./styles/data.css";
import "./styles/results.css";
import "./styles/shell.css";
import "./styles/charts.css";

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
        <p className="error" id="crash">The workbench stopped: {String(this.state.error.message || this.state.error)}. Reload the page.</p>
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
