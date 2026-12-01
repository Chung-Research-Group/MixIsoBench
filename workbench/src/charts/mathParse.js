// Chart text as LaTeX writes it. A plain label string becomes a list of runs: upright text, italic variables,
// subscripts and superscripts. MathText.jsx draws the runs. This file has no React, so that a test can call it.
import { formulaParts } from "../shared/format.js";

export const MINUS = "−";
// Size of a subscript or a superscript, and the shift of its baseline, in em of the text size. The values are those of TeX.
export const SCRIPT = { size: 0.7, sub: 0.2, sup: 0.36 };

const SUPERSCRIPTS = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻";
const SUBSCRIPTS = "₀₁₂₃₄₅₆₇₈₉₊₋";
const PLAIN_SCRIPTS = "0123456789+" + MINUS;
const GREEK = "α-ωϑϕϖϱϵ";
const LOWER_GREEK = new RegExp(`^[${GREEK}]+$`);
// A variable with an index: one small letter and one or two digits (y1, q2, ψ1).
const VARIABLE = new RegExp(`^([a-z${GREEK}])(\\d{1,2})$`);
const WORD = /[\p{L}0-9_]+/uy;
const POWER = /\^(?:\{([^}]*)\}|([+\-−]?\d+))/y;
const INDEX = /_\{([^}]*)\}/y;
const SCIENTIFIC = /(\d+(?:\.\d+)?)[eE]([+\-−]?\d+)(?![\p{L}0-9_.])/uy;
const UNICODE_SUP = new RegExp(`[${SUPERSCRIPTS}]+`, "y");
const UNICODE_SUB = new RegExp(`[${SUBSCRIPTS}]+`, "y");
const WORD_CHAR = /[\p{L}0-9_]/u;
// A hyphen with a space on each side is a minus sign between two variables or numbers: x1 - y1, 5 - 3.
const MINUS_AFTER = new RegExp(`(?:(?:^|[^\\p{L}0-9_])[a-z${GREEK}]\\d{1,2}|\\d|\\)) $`, "u");
const MINUS_BEFORE = new RegExp(`^ (?:[a-z${GREEK}]\\d{1,2}(?![\\p{L}0-9_])|\\d|\\()`, "u");
// A unit of length with a power: cm3 and nm2 always, m2 and m3 only next to a slash or a parenthesis, as in (m2/g).
const UNIT_POWER = /^(m|cm|mm|dm|nm|km|[µμ]m)([23])$/;

const minus = (text) => text.replace(/-/g, MINUS);

// The runs of a label: [{ t: text, it: italic, s: 1 superscript, -1 subscript, 0 base line }].
// - A chemical formula gets subscript counts: CO2, CH4, C2H6. A word with an underscore stays as it is (EL_free, dsEL_P2).
// - A small letter with an index is an italic variable with a subscript: y1, x2, q1. Small Greek letters are italic.
// - "^" starts a superscript: 10^-3, 10^{-3}, cm^3. "_{...}" starts a subscript. 1e-3 becomes a power of ten.
// - A unit of length with a power gets a superscript: cm3/g, m2/g.
// - A hyphen in front of a number is a minus sign. Other words, numbers and units stay upright.
export function mathRuns(text) {
  if (typeof text !== "string" && typeof text !== "number") return [];
  const source = String(text);
  const runs = [];
  const push = (t, it = false, s = 0) => {
    if (!t) return;
    const last = runs[runs.length - 1];
    if (last && last.it === it && last.s === s) last.t += t;
    else runs.push({ t, it, s });
  };
  const script = (content, s) => {
    const inner = minus(content.trim());
    push(inner, /^[a-z]$/.test(inner) || LOWER_GREEK.test(inner), s);
  };
  const at = (pattern, i) => {
    pattern.lastIndex = i;
    return pattern.exec(source);
  };
  let i = 0;
  while (i < source.length) {
    const before = i > 0 ? source[i - 1] : "";
    const ch = source[i];
    let found;
    if (ch === "^" && (found = at(POWER, i))) {
      script(found[1] ?? found[2], 1);
    } else if (ch === "_" && !WORD_CHAR.test(before) && (found = at(INDEX, i))) {
      script(found[1], -1);
    } else if ((found = at(UNICODE_SUP, i))) {
      push([...found[0]].map((c) => PLAIN_SCRIPTS[SUPERSCRIPTS.indexOf(c)]).join(""), false, 1);
    } else if ((found = at(UNICODE_SUB, i))) {
      push([...found[0]].map((c) => PLAIN_SCRIPTS[SUBSCRIPTS.indexOf(c)]).join(""), false, -1);
    } else if (ch >= "0" && ch <= "9" && !WORD_CHAR.test(before) && before !== "." && (found = at(SCIENTIFIC, i))) {
      // 1e-3 is 10^-3; 2.5e-3 is 2.5×10^-3.
      if (Number(found[1]) !== 1) push(found[1] + "×");
      push("10");
      push(minus(String(parseInt(found[2].replace(MINUS, "-"), 10))), false, 1);
    } else if ((found = at(WORD, i))) {
      const word = found[0];
      const formula = formulaParts(word);
      const next = source[i + word.length] || "";
      let unit = formula ? null : UNIT_POWER.exec(word);
      if (unit && unit[1] === "m" && !(before === "/" || before === "(" || next === "/" || next === ")")) unit = null;
      const variable = formula || unit ? null : VARIABLE.exec(word);
      if (unit) {
        push(unit[1]);
        push(unit[2], false, 1);
      } else if (formula) {
        for (const [symbol, count] of formula) {
          push(symbol);
          push(count, false, -1);
        }
      } else if (variable) {
        push(variable[1], true);
        push(variable[2], false, -1);
      } else if (word.length > 1 && word.endsWith("_") && source[i + word.length] === "{" && (found = at(INDEX, i + word.length - 1))) {
        // q_{sat}: a word, then a subscript in braces.
        const head = word.slice(0, -1);
        push(head, /^[a-z]$/.test(head) || LOWER_GREEK.test(head));
        script(found[1], -1);
        i += word.length - 1 + found[0].length;
        continue;
      } else {
        push(word, LOWER_GREEK.test(word));
      }
      i += word.length;
      continue;
    } else if (ch === "-" && /[0-9.]/.test(source[i + 1] || "") && (before === "" || /[\s(\[{=,;:×*/<>~]/.test(before))) {
      push(MINUS);
      i += 1;
      continue;
    } else if (ch === "-" && MINUS_AFTER.test(source.slice(0, i)) && MINUS_BEFORE.test(source.slice(i + 1))) {
      push(MINUS);
      i += 1;
      continue;
    } else {
      push(ch);
      i += 1;
      continue;
    }
    i += found[0].length;
  }
  return runs;
}

// Advance widths of the two fonts in 1/1000 em, from the font metrics of KaTeX (katex/src/fontMetricsData.js).
// Upright font (KaTeX_Main-Regular): the characters 32 to 126.
const MAIN = [
  250, 278, 500, 833, 500, 833, 778, 278, 389, 389, 500, 778, 278, 333, 278, 500, 500, 500, 500, 500, 500, 500, 500, 500, 500, 500, 278, 278, 778, 778, 778, 472,
  778, 750, 708, 722, 764, 681, 653, 785, 750, 361, 514, 778, 625, 917, 750, 778, 681, 778, 736, 556, 722, 750, 750, 1028, 750, 750, 611, 278, 500, 278, 500, 500,
  500, 500, 556, 444, 556, 444, 306, 500, 556, 278, 306, 528, 278, 833, 556, 500, 556, 528, 392, 394, 389, 556, 528, 722, 528, 528, 444, 500, 278, 500, 500,
];
const MAIN_MORE = { "−": 778, "×": 778, "°": 750, "–": 500, "—": 1000, "⋅": 278, "±": 778, "÷": 778, Γ: 625, Δ: 833, Θ: 778, Λ: 694, Ξ: 667, Π: 750, Σ: 722, Υ: 778, Φ: 722, Ψ: 778, Ω: 722, "≤": 778, "≥": 778, "≈": 778, "∞": 1000, "→": 1000 };
// Italic font (KaTeX_Math-Italic): the letters a to z, then α to ω.
const ITALIC = [529, 429, 433, 520, 466, 490, 477, 576, 345, 412, 521, 298, 878, 600, 485, 503, 446, 451, 469, 361, 572, 485, 716, 572, 490, 465];
const ITALIC_GREEK = [640, 566, 518, 444, 466, 438, 497, 469, 354, 576, 583, 603, 494, 438, 485, 570, 517, 363, 571, 437, 540, 654, 626, 651, 622];

function advance(ch, italic) {
  const code = ch.codePointAt(0);
  if (italic) {
    if (code >= 97 && code <= 122) return ITALIC[code - 97];
    if (code >= 0x3b1 && code <= 0x3c9) return ITALIC_GREEK[code - 0x3b1];
  }
  if (code >= 32 && code <= 126) return MAIN[code - 32];
  if (MAIN_MORE[ch]) return MAIN_MORE[ch];
  // A character of another font: a wide character (Korean, Chinese, Japanese) or an average letter.
  return code >= 0x1100 ? 1000 : 560;
}

// Width in px of a label at this font size. The chart uses it for the margins and the legend box.
export function mathWidth(text, size) {
  let em = 0;
  for (const run of mathRuns(text)) {
    let sum = 0;
    for (const ch of run.t) sum += advance(ch, run.it);
    em += (sum / 1000) * (run.s ? SCRIPT.size : 1);
  }
  return em * size;
}
