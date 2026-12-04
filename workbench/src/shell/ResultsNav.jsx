import { useCallback, useEffect, useLayoutEffect, useRef, useState } from "react";
import { flushSync } from "react-dom";
import { SECTIONS, sectionOf } from "../nav.js";
import { Segmented, Term } from "../shared/ui.jsx";

// Why the Ranking section has no content without binary data. The title of the button shows it.
const RANKING_NEEDS = "The ranking needs measured binary data. Load a Binary data table in step 1.";
// The width of the temperature list with its label, before the page has measured it.
const LIST_WIDTH = 210;

// The sections of the results in one row, and the temperature of the results on the right.
// The row stays at the top of the window. In a narrow window the sections scroll sideways: a fade at an edge
// shows that more sections are there, and the open section stays in view.
// ``target`` gives the view that a section opens (the Explore section has two views).
// ``across`` is null for a run at one temperature. For two temperatures or more, the switch is a row of
// buttons if the row has room for it, and a list if not.
export default function ResultsNav({ view, onGo, target, across, hasBinary }) {
  const current = sectionOf(view);
  const inner = useRef(null);
  const row = useRef(null);
  const box = useRef(null);
  // The widths that the two forms of the temperature switch need, for the temperatures of ``key``.
  const widths = useRef({ key: "", buttons: 0, list: 0 });
  const [more, setMore] = useState({ left: false, right: false });
  const labels = across ? across.temperatures.map((t, i) => `${t} K${across.reports[i].measured ? "" : " (fit)"}`) : [];
  const key = labels.join("|");
  // The form of the temperature switch for these temperatures. New temperatures start with the buttons, so that
  // the page can measure them.
  const [form, setForm] = useState({ key, control: "buttons", stacked: false });
  const control = form.key === key ? form.control : "buttons";
  const stacked = form.key === key ? form.stacked : false;

  const fit = useCallback(() => {
    const strip = row.current;
    if (!strip) return;
    // More sections on the left or on the right of the part in view.
    const left = strip.scrollLeft > 1;
    const right = strip.scrollLeft + strip.clientWidth < strip.scrollWidth - 1;
    setMore((m) => (m.left === left && m.right === right ? m : { left, right }));
    const temps = box.current;
    if (!temps || !inner.current) return;
    // The room in the row, and the widths that the sections and the switch need.
    const frame = getComputedStyle(inner.current);
    const room = inner.current.clientWidth - parseFloat(frame.paddingLeft) - parseFloat(frame.paddingRight);
    const gap = parseFloat(frame.columnGap) || 0;
    const edge = getComputedStyle(strip.parentNode);
    const sections = strip.scrollWidth + parseFloat(edge.marginLeft) + parseFloat(edge.marginRight);
    const shown = temps.dataset.control;
    const forKey = temps.dataset.key;
    if (widths.current.key !== forKey) widths.current = { key: forKey, buttons: 0, list: 0 };
    widths.current[shown] = temps.offsetWidth;
    const { buttons, list } = widths.current;
    // The buttons go next to the sections if they fit there. If not, the list goes next to the sections.
    // If the list does not fit there either, the switch gets its own row: buttons if they fit in it, the list if not.
    let next = shown;
    if (buttons) {
      if (sections + gap + buttons <= room) next = "buttons";
      else if (sections + gap + (list || LIST_WIDTH) <= room) next = "list";
      else next = buttons <= room ? "buttons" : "list";
    }
    // The page measures the new form after it shows, so the row of the switch is known only for the form in view.
    const below = next === shown && sections + gap + temps.offsetWidth > room;
    setForm((f) => (f.key === forKey && f.control === next && f.stacked === below ? f : { key: forKey, control: next, stacked: below }));
  }, []);

  // Measure after each change of the row, before the browser paints.
  useLayoutEffect(() => {
    fit();
  });
  useEffect(() => {
    const strip = row.current;
    const onScroll = () => fit();
    // A change of the window width can change the form of the switch. The page then shows the new form at once.
    const onResize = () => flushSync(fit);
    strip.addEventListener("scroll", onScroll, { passive: true });
    window.addEventListener("resize", onResize);
    // The text gets its final width when the fonts of the page are ready.
    let live = true;
    if (document.fonts && document.fonts.ready) document.fonts.ready.then(() => live && fit());
    return () => {
      live = false;
      strip.removeEventListener("scroll", onScroll);
      window.removeEventListener("resize", onResize);
    };
  }, [fit]);
  // Keep the open section in view.
  useEffect(() => {
    const strip = row.current;
    const on = strip && strip.querySelector("button.is-on");
    if (!on) return;
    const space = 32;
    if (on.offsetLeft - space < strip.scrollLeft) strip.scrollLeft = Math.max(0, on.offsetLeft - space);
    else if (on.offsetLeft + on.offsetWidth + space > strip.scrollLeft + strip.clientWidth) strip.scrollLeft = on.offsetLeft + on.offsetWidth + space - strip.clientWidth;
    fit();
  }, [view, fit]);

  return (
    <nav className="results-nav" id="results-nav" aria-label="Results" data-stacked={stacked || undefined}>
      <div className="results-nav-inner" ref={inner}>
        <div className="results-scroll" data-more-left={more.left || undefined} data-more-right={more.right || undefined}>
          <div className="results-sections" id="results-sections" ref={row}>
            {SECTIONS.map((section) => {
              const on = current === section.id;
              const quiet = section.id === "ranking" && !hasBinary;
              return (
                <button
                  key={section.id}
                  type="button"
                  data-section={section.id}
                  data-view={target(section.id)}
                  className={(on ? "is-on" : "") + (quiet ? " is-quiet" : "")}
                  aria-current={on ? "page" : undefined}
                  title={quiet ? RANKING_NEEDS : undefined}
                  onClick={() => onGo(target(section.id))}
                >
                  {section.label}
                </button>
              );
            })}
          </div>
        </div>
        {across ? (
          <div className="results-temps" id="temperature">
            <div className="results-temps-box" ref={box} data-control={control} data-key={key}>
              <span className="results-temps-label"><Term id="temperature-switch">Temperature</Term></span>
              {control === "buttons" ? (
                <Segmented label="Temperature" small value={across.index} onChange={across.onIndex} options={labels.map((label, i) => ({ value: i, label }))} />
              ) : (
                <select id="temperature-list" aria-label="Temperature" value={across.index} onChange={(e) => across.onIndex(Number(e.target.value))}>
                  {labels.map((label, i) => (
                    <option key={label} value={i}>{label}</option>
                  ))}
                </select>
              )}
            </div>
          </div>
        ) : null}
      </div>
    </nav>
  );
}
