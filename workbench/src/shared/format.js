export const fin = (v) => v != null && Number.isFinite(v);

export function num(v, digits = 3) {
  if (!fin(v)) return "–";
  if (v === 0) return "0";
  const a = Math.abs(v);
  return a >= 1e4 || a < 1e-3 ? v.toExponential(digits - 1) : String(+v.toPrecision(digits));
}

export function pct(v, digits = 2) {
  if (!fin(v)) return "–";
  const a = Math.abs(v);
  return (a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : v.toFixed(digits)) + "%";
}

export const shortForm = (form) => form.replace(/ \(.*\)$/, "");

// Why screening retains or excludes a workflow, as one sentence part for the tag.
export function screenReason(row) {
  if (row.overridden) return row.retained ? "included by hand" : "excluded by hand";
  return row.retained ? "" : row.reasons.join("; ");
}

// Chemical formulas. A formula is a sequence of element symbols, each with an optional count: CO2, CH4, H2O, C2H6, SF6.
const ELEMENTS = new Set(
  ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe " +
    "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr " +
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og D").split(" "),
);
// One element with a count is a formula only for these molecules. P2, K1 or C2 can be a name or a variable.
const MOLECULES = new Set(["H2", "D2", "N2", "O2", "O3", "F2", "Cl2", "Br2", "I2", "P4", "S8", "C60", "C70"]);
const SUBSCRIPT_DIGITS = "₀₁₂₃₄₅₆₇₈₉";

// The parts of a chemical formula: "C2H6" gives [["C", "2"], ["H", "6"]]. The result is null if the word is not a formula.
// A formula starts with a capital letter, has one count or more, and has no count of 1 and no other character.
export function formulaParts(word) {
  if (typeof word !== "string" || !/^[A-Z][A-Za-z0-9]*$/.test(word) || !/\d/.test(word)) return null;
  const parts = [];
  let i = 0;
  while (i < word.length) {
    let symbol = word.slice(i, i + 2);
    if (!/^[A-Z][a-z]$/.test(symbol) || !ELEMENTS.has(symbol)) symbol = word[i];
    if (!ELEMENTS.has(symbol)) return null;
    i += symbol.length;
    let count = "";
    while (i < word.length && word[i] >= "0" && word[i] <= "9") count += word[i++];
    if (count && (count[0] === "0" || count === "1" || count.length > 3)) return null;
    parts.push([symbol, count]);
  }
  if (parts.length === 1 && !MOLECULES.has(word)) return null;
  return parts;
}

// A gas name for HTML text: a chemical formula gets subscript digits (CO2 gives CO₂). Other text stays the same.
export function chem(name) {
  const parts = typeof name === "string" ? formulaParts(name.trim()) : null;
  if (!parts) return name;
  return parts.map(([symbol, count]) => symbol + [...count].map((digit) => SUBSCRIPT_DIGITS[digit]).join("")).join("");
}

// The same for a sentence: each word that is a chemical formula gets subscript digits.
export const chemText = (text) => (typeof text === "string" ? text.replace(/[A-Za-z0-9_]+/g, (word) => chem(word)) : text);

// Selectivity (x1/x2) / (y1/y2) from the two loadings at the gas mole fraction y1; NaN where it is not defined.
export const selectivity = (q1, q2, y) => (fin(q1) && fin(q2) && q1 > 0 && q2 > 0 && y > 0 && y < 1 ? q1 / q2 / (y / (1 - y)) : NaN);

// Half the distance from list[j] to its nearest neighbour: the reference points closer than this to a grid value
// belong to it. The grid can be uneven, because it also contains the compositions and pressures of binary data points.
export const halfGap = (list, j) => Math.min(j > 0 ? list[j] - list[j - 1] : Infinity, j < list.length - 1 ? list[j + 1] - list[j] : Infinity) / 2;
