// The views of the page. The id of a view is the hash of the address, and the main element has the id "view-<id>".
// The start view has no step. Data and Models are steps 1 and 2. Step 3 (Results) has five sections.

export const STEPS = [
  { id: "data", number: 1, label: "Data" },
  { id: "models", number: 2, label: "Models" },
  { id: "results", number: 3, label: "Results" },
];

// The sections of the results, in the order of the questions of a reader. A section with two views
// (Explore) shows a switch between its views.
export const SECTIONS = [
  { id: "overview", label: "Overview", views: ["overview"] },
  { id: "consensus", label: "Consensus", views: ["consensus"] },
  { id: "screen", label: "Screening", views: ["screen"] },
  { id: "ranking", label: "Ranking", views: ["ranking"] },
  { id: "explore", label: "Explore", views: ["surface", "diagrams"] },
];

export const VIEW_LABELS = {
  start: "Start",
  data: "Data",
  models: "Models",
  overview: "Overview",
  consensus: "Consensus",
  screen: "Screening",
  ranking: "Ranking",
  surface: "Maps",
  diagrams: "Diagrams",
};

export const RESULT_VIEWS = SECTIONS.flatMap((section) => section.views);
export const isResultView = (view) => RESULT_VIEWS.includes(view);
// The step of a view: "data", "models", "results", or null for the start view.
export const stepOf = (view) => (view === "start" ? null : isResultView(view) ? "results" : view);
// The section of a results view, or null.
export const sectionOf = (view) => (SECTIONS.find((section) => section.views.includes(view)) || { id: null }).id;

// Other names for a view, so that an old link or a short name opens a view.
const ALIAS = { home: "start", results: "overview", explore: "surface", maps: "surface", setup: "models", workflows: "models" };

export function viewOf(name) {
  const id = ALIAS[name] || name;
  return id in VIEW_LABELS ? id : null;
}

export function viewFromHash() {
  const name = typeof window !== "undefined" ? window.location.hash.slice(1) : "";
  return viewOf(name) || "start";
}
