# Workbench source

This folder holds the source of the MixIsoBench workbench. The workbench is a browser page that fits the mixture workflows to two pure-component isotherms, screens the workflows, draws the loading surfaces and ranks the workflows against binary reference loadings. The **Thermodynamic consistency** sheet of the page explains the stability and symmetry tests of screening.

The page is one HTML file. It runs the Python package `mixture_isotherms` in the browser with [Pyodide](https://pyodide.org), so the fits and the scores are those of `mixisobench predict`. For the use of the page, see the [workbench guide](../docs/guides/workbench.md).

## Folders

```text
workbench/
├── index.html          Page template. It holds the placeholder __MIXISOBENCH_CONFIG__ for the configuration.
├── vite.config.js      Vite settings: React, one-file output, and the configuration for the dev server.
├── scripts/            Node and Python scripts for the build and for the Pyodide checks.
└── src/
    ├── main.jsx        Entry point. Reads the configuration from the page and starts App.
    ├── App.jsx         State of the page. It gives each view its data and puts the parts on the page.
    ├── nav.js          List of the views: the start view, the steps Data and Models, and the sections of the results.
    ├── shell/          Top bar with the logo and the three steps, navigation of the results, and a results view before a run.
    ├── views/          One file for each view: Start (with StartHistory), Data, Setup (step 2: Models), Overview, Consensus,
    │   │               Screening, Ranking, and Surface (Maps) and Diagrams with ExploreBar for the Explore section.
    │   ├── setup/      Parts of step 2: the family cards, the workflow list, the conditions of the run and the Run bar.
    │   │               familyArt.js holds the family schematics. scripts/family-art.mjs writes it.
    │   └── sheets/     One file for each sheet (dialog): Help, Thermodynamic consistency, Table formats and Wilkins.
    ├── charts/         SVG charts: line chart, heat map, mathematical text, scales and colours.
    ├── shared/         Parts that more than one file uses: controls (ui.jsx), table parts, number format, logo, host functions (host.js).
    ├── help/           Help text: the glossary entries for the dotted words and for the Help sheet.
    ├── python/         Bridge to Python: engine.js starts Pyodide in a web worker (worker.js) or on the page.
    └── styles/         CSS: base.css (fonts, design tokens, shared styles), primitives.css (page heading, panel, key
                        numbers, message) and one file for each area of the page.
```

## How the page loads the Python package

1. `mixisobench app` reads the built page from `src/mixture_isotherms/app/workbench.html`. It replaces the placeholder with a JSON configuration: the package version, the Pyodide URL, the repository URL, the source files of the package and the bundled examples. The Python function is `build_workbench` in `src/mixture_isotherms/workbench.py`.
2. `src/main.jsx` reads this JSON from the script element `mixisobench-config`. If the placeholder is still there, the page tells you to run `mixisobench app`.
3. `src/python/engine.js` starts a web worker. The build puts the text of `worker.js` into the bundle (`?raw` import), and the engine starts the worker from a blob URL. Thus the page needs no other file.
4. The worker loads `pyodide.js` from the configured URL. It makes sure that WebAssembly runs and that `pyodide-lock.json` can be downloaded. Then it starts Pyodide and loads numpy and scipy.
5. The worker writes the package files into the Pyodide file system below `/mixisobench` and imports `mixture_isotherms.web`. Each request of the page is a message `{id, method, args}`. The worker calls `web.call(method, args, progress)` and sends back the progress and the result.
6. If the browser blocks the web worker, the engine runs Pyodide on the page thread. It then uses `web.start` and `web.step`, so the page can draw between two time slices.

The default Pyodide URL is `PYODIDE_URL` in `src/mixture_isotherms/workbench.py`. Use `mixisobench app --pyodide-url URL` to load Pyodide from a different server, for example a mirror on your network.

## Run the development server

Node.js 22 is necessary. From the repository root:

```sh
cd workbench
npm ci
npm run dev
```

Open the address that Vite prints. The dev server puts the same configuration into the page as `mixisobench app` does. It reads the package source in `../src/mixture_isotherms` each time that you load the page, so a change of the Python code shows after a reload.

## Build the page

```sh
cd workbench
npm run build
```

The build does three steps:

1. `scripts/family-art.mjs` writes `src/views/setup/familyArt.js` from `docs/assets/model-families.svg`: the schematic of each model family for the cards of step 2. It finds a schematic by its attributes `data-family` and `data-first`.
2. `vite build` writes `dist/index.html`. The page has all JavaScript, CSS and fonts in one file.
3. `scripts/install-template.mjs` makes sure that the page has the placeholder one time and loads no separate asset files. Then it copies the page to `src/mixture_isotherms/app/workbench.html`.

To check the page in a browser, run `mixisobench app` from the repository root after the build.

## Why the built page is in the repository

`mixisobench app` reads `src/mixture_isotherms/app/workbench.html` from the installed package. Thus a user who installs MixIsoBench with pip gets the workbench without Node.js. Commit the built page together with each change of the source in `workbench/`. The test workflow (`.github/workflows/tests.yml`) builds the page again and fails if the committed page is different from the build.
