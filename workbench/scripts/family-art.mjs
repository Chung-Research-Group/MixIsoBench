// Writes src/views/setup/familyArt.js from docs/assets/model-families.svg: the schematic of each model family,
// for the family cards of step 2. `npm run build` runs this script first, so the cards follow the figure.
// Each schematic is the group with the attributes data-family and data-first. Its drawing is in the units of the
// figure source, 106 by 38, and the page sizes it with ART_BOX.
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const source = path.resolve(here, "../../docs/assets/model-families.svg");
const target = path.resolve(here, "../src/views/setup/familyArt.js");

const unescape = (text) => text.replace(/&lt;/g, "<").replace(/&gt;/g, ">").replace(/&quot;/g, '"').replace(/&apos;/g, "'").replace(/&amp;/g, "&");
const svg = fs.readFileSync(source, "utf8");
const groups = [...svg.matchAll(/<g data-family="([^"]+)" data-first="([^"]+)" transform="[^"]*">\n([\s\S]*?)\n<\/g>/g)];
if (groups.length !== 8) throw new Error(`${source} has ${groups.length} family schematics; 8 were expected`);

const families = groups.map(([, family, first, body]) => {
  if (body.includes("<g")) throw new Error(`The schematic of ${family} has a nested group`);
  // The ids are not used by the drawing and would repeat on the page. The page sets the font.
  const art = body.replace(/ id="[^"]*"/g, "").replace(/ font-family="[^"]*"/g, "");
  const [, authors, year] = unescape(first).match(/^(.*) \((\d{4})\)$/) || [];
  if (!year) throw new Error(`The first model of ${family} has no year: ${first}`);
  return { family: unescape(family), authors, year: Number(year), art };
});

const text = `// Written by scripts/family-art.mjs from docs/assets/model-families.svg. Do not edit.
// The schematic of each model family, in the order of the first model of each family.
export const ART_BOX = "-1 -1 108 40";
export const FAMILY_ART = ${JSON.stringify(families, null, 2)};
`;
if (!fs.existsSync(target) || fs.readFileSync(target, "utf8") !== text) {
  fs.writeFileSync(target, text);
  console.log(`Wrote ${path.relative(process.cwd(), target)}`);
}
