import { useEffect, useRef, useState } from "react";
import { fin, num, pct } from "./format.js";

// Parts that the Screening, Consensus and Ranking tables share.

// A percentage without the percent sign, for a column that has the unit in its heading.
export const pctValue = (v, digits = 2) => (fin(v) ? pct(v, digits).slice(0, -1) : "–");

// A number as num() gives it, with a power of ten in place of the e notation: 1.45e-4 gives 1.45×10⁻⁴.
export function Num({ v, digits = 3 }) {
  const text = num(v, digits);
  const e = /^(-?[\d.]+)e([+-])(\d+)$/.exec(text);
  if (!e) return text.replace("-", "−");
  return (
    <>
      {e[1].replace("-", "−")}×10<sup>{(e[2] === "-" ? "−" : "") + e[3]}</sup>
    </>
  );
}

// The sort state of a table: [key, direction], with direction 1 for ascending and −1 for descending.
// A click on the sorted column turns the direction. A click on another column sorts it in its first direction.
export function useSort(initial) {
  const [sort, setSort] = useState(initial);
  const toggle = (key, first = 1) => setSort(([k, d]) => (k === key ? [key, -d] : [key, first]));
  return [sort, toggle];
}

// Sort rows by the value that ``get`` gives. Rows without a finite value stay at the end, in their order.
export function sortRows(rows, get, direction) {
  const keyed = rows.map((row, i) => [row, get(row), i]);
  return keyed
    .sort((a, b) => {
      const fa = fin(a[1]);
      const fb = fin(b[1]);
      if (fa !== fb) return fa ? -1 : 1;
      if (!fa || a[1] === b[1]) return a[2] - b[2];
      return direction * (a[1] - b[1]);
    })
    .map(([row]) => row);
}

// A column heading that sorts the table. The heading text is the button, so a keyboard can use it.
export function SortTh({ id, sort, onSort, first = 1, className = "num", label, children, ...rest }) {
  const on = sort[0] === id;
  const up = on && sort[1] > 0;
  return (
    <th className={className} aria-sort={on ? (up ? "ascending" : "descending") : undefined} {...rest}>
      <button type="button" className={"sort" + (on ? " is-on" : "")} aria-label={label} onClick={() => onSort(id, first)}>
        {children}
        <span className="sort-mark" aria-hidden="true">{on ? (up ? "▲" : "▼") : ""}</span>
      </button>
    </th>
  );
}

// The selected row stays visible in its scroll box when the selection changes (for example from the header).
// Only the box scrolls, not the page.
export function useKeepInView(key) {
  const box = useRef(null);
  useEffect(() => {
    const wrap = box.current;
    const row = wrap && wrap.querySelector("tbody tr.is-current");
    if (!row) return;
    const head = wrap.querySelector("thead");
    const room = wrap.getBoundingClientRect();
    const top = room.top + (head ? head.offsetHeight : 0);
    const place = row.getBoundingClientRect();
    if (place.top < top) wrap.scrollTop -= top - place.top;
    else if (place.bottom > room.bottom) wrap.scrollTop += place.bottom - room.bottom;
  }, [key]);
  return box;
}

// The workflow ID in a table row. The row selects the workflow on a click. The button gives the same to a keyboard.
export function RowPick({ id }) {
  return (
    <button type="button" className="wf-button">
      {id}
    </button>
  );
}
