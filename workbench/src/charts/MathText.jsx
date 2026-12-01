import { formulaParts } from "../shared/format.js";
import { SCRIPT, mathRuns } from "./mathParse.js";

// A label as SVG text, as LaTeX writes it: formulas with subscripts, italic variables, powers with superscripts.
// The rules are in mathParse.js. `size` is the font size in px. The other props go to the <text> element.
// A subscript or a superscript is a <tspan> with a smaller font and a shifted baseline. The next <tspan> moves the baseline back.
export default function MathText({ text, size, className, style, children, ...place }) {
  const label = text ?? children;
  // A label that is not a string has no runs. It is drawn as it is.
  const other = typeof label === "string" || typeof label === "number" ? null : label;
  const runs = mathRuns(label);
  let level = 0; // The shift of the baseline now, in em of the text size. A positive value is down.
  return (
    <text {...place} className={className ? "math " + className : "math"} style={size ? { ...style, fontSize: size } : style}>
      {other}
      {runs.map((run, i) => {
        const shift = run.s > 0 ? -SCRIPT.sup : run.s < 0 ? SCRIPT.sub : 0;
        const scale = run.s ? SCRIPT.size : 1;
        const dy = (shift - level) / scale;
        level = shift;
        return (
          <tspan key={i} dy={dy ? dy.toFixed(3) + "em" : undefined} className={run.it ? "math-it" : undefined} style={run.s ? { fontSize: SCRIPT.size * 100 + "%" } : undefined}>
            {run.t}
          </tspan>
        );
      })}
    </text>
  );
}

// The same label as HTML, for a legend below a chart.
export function MathSpan({ text }) {
  if (typeof text !== "string" && typeof text !== "number") return <span className="math">{text}</span>;
  return (
    <span className="math">
      {mathRuns(text).map((run, i) => {
        const inner = run.it ? <i className="math-it">{run.t}</i> : run.t;
        if (run.s > 0) return <sup key={i}>{inner}</sup>;
        if (run.s < 0) return <sub key={i}>{inner}</sub>;
        return <span key={i}>{inner}</span>;
      })}
    </span>
  );
}

// A gas name or a sentence as HTML in the font of the page: each chemical formula gets its counts in <sub> elements.
// The other text stays the same. Use it where the subscript characters of chem() do not look good.
export function Chem({ text }) {
  return (
    <span className="chem">
      {String(text ?? "")
        .split(/([A-Za-z0-9_]+)/)
        .map((word, i) => {
          const parts = i % 2 ? formulaParts(word) : null;
          if (!parts) return word;
          return parts.map(([symbol, count], k) => (
            <span key={i + "-" + k}>
              {symbol}
              {count ? <sub>{count}</sub> : null}
            </span>
          ));
        })}
    </span>
  );
}
