import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import { viteSingleFile } from "vite-plugin-singlefile";
import { PLACEHOLDER, pythonConfig } from "./scripts/python-config.mjs";

// `mixisobench app` writes the package source into the built page. The development server does the same on the fly.
const devConfig = () => ({
  name: "mixisobench-dev-config",
  apply: "serve",
  transformIndexHtml: (html) => html.replace(PLACEHOLDER, JSON.stringify(pythonConfig()).replace(/</g, "\\u003c")),
});

export default defineConfig({
  base: "./",
  plugins: [react(), viteSingleFile(), devConfig()],
  build: { target: "es2020", chunkSizeWarningLimit: 2000 },
});
