import { createRoot } from "react-dom/client";
import App from "./App.jsx";
import "./styles.css";

const config = JSON.parse(document.getElementById("mixisobench-config").textContent);
createRoot(document.getElementById("root")).render(<App config={config} />);
