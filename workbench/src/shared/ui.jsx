import { useEffect, useLayoutEffect, useRef, useState } from "react";
import { GLOSSARY } from "../help/glossary.js";

// A word that opens its explanation in a bubble. Click the word; click elsewhere or press Escape to close.
// ``note`` is a sentence about this one item, shown before the general entry.
export function Term({ id, note, children }) {
  const [open, setOpen] = useState(false);
  const [place, setPlace] = useState(null);
  const anchor = useRef(null);
  const bubble = useRef(null);
  const entry = GLOSSARY[id];
  useLayoutEffect(() => {
    if (!open) return;
    const box = anchor.current.getBoundingClientRect();
    const width = Math.min(340, window.innerWidth - 16);
    const height = bubble.current ? bubble.current.offsetHeight : 0;
    const below = box.bottom + 8 + height <= window.innerHeight || box.top - 8 - height < 0;
    setPlace({ left: Math.max(8, Math.min(box.left, window.innerWidth - width - 8)), top: below ? box.bottom + 8 : box.top - 8 - height, width });
  }, [open]);
  useEffect(() => {
    if (!open) return undefined;
    const close = (event) => {
      if (event.type === "keydown" ? event.key === "Escape" : !(anchor.current.contains(event.target) || (bubble.current && bubble.current.contains(event.target)))) setOpen(false);
    };
    // The bubble has a fixed place, so it closes when the page moves. A scroll that brought the word into
    // view can end after the click, so the page starts to listen a moment later.
    const away = () => setOpen(false);
    document.addEventListener("pointerdown", close);
    document.addEventListener("keydown", close);
    const later = setTimeout(() => {
      window.addEventListener("scroll", away, true);
      window.addEventListener("resize", away);
    }, 300);
    return () => {
      clearTimeout(later);
      document.removeEventListener("pointerdown", close);
      document.removeEventListener("keydown", close);
      window.removeEventListener("scroll", away, true);
      window.removeEventListener("resize", away);
    };
  }, [open]);
  if (!entry) return children;
  return (
    <>
      <button type="button" className="term" ref={anchor} aria-expanded={open} data-term={id} onClick={(e) => { e.preventDefault(); e.stopPropagation(); setOpen((v) => !v); }}>
        {children || entry[0]}
      </button>
      {open ? (
        <span className="bubble" role="tooltip" ref={bubble} style={place ? { left: place.left, top: place.top, width: place.width } : { visibility: "hidden" }}>
          <b>{entry[0]}</b>
          {note ? <span className="bubble-note">{note}</span> : null}
          {entry[1]}
        </span>
      ) : null}
    </>
  );
}

export function Segmented({ options, value, onChange, label, small }) {
  return (
    <div className={"segmented" + (small ? " segmented-small" : "")} role="group" aria-label={label}>
      {options.map((o) => (
        <button key={o.value} type="button" className={o.value === value ? "is-on" : ""} aria-pressed={o.value === value} onClick={() => onChange(o.value)}>
          {o.color ? <span className="swatch" style={{ "--chip": o.color }} /> : null}
          {o.label}
        </button>
      ))}
    </div>
  );
}

export function Tag({ kind, children }) {
  return <span className={"tag" + (kind ? " tag-" + kind : "")}>{children}</span>;
}

// A view without content: a title, one or two sentences, and optional parts below them (a progress bar or a button).
// ``action`` is { label, onClick } for one button. ``tone`` "error" gives the panel the colour of an error.
export function Empty({ title, children, action, footer, tone }) {
  return (
    <div className={"empty" + (tone ? " empty-" + tone : "")} role={tone === "error" ? "alert" : undefined}>
      <p className="empty-title">{title}</p>
      {children ? <p>{children}</p> : null}
      {footer}
      {action ? (
        <button type="button" className="button primary empty-action" onClick={action.onClick}>{action.label}</button>
      ) : null}
    </div>
  );
}

// A dialog over the page. Escape or a click on the backdrop closes it. The Close button gets the focus when the
// dialog opens, and the focus goes back to the control that opened it when the dialog closes.
export function Sheet({ id, title, label, onClose, wide, children }) {
  const close = useRef(onClose);
  close.current = onClose;
  const button = useRef(null);
  useEffect(() => {
    const before = document.activeElement;
    if (button.current) button.current.focus({ preventScroll: true });
    const onKey = (event) => event.key === "Escape" && close.current();
    window.addEventListener("keydown", onKey);
    return () => {
      window.removeEventListener("keydown", onKey);
      if (before && typeof before.focus === "function" && document.contains(before)) before.focus({ preventScroll: true });
    };
  }, []);
  return (
    <div className="sheet-backdrop" onClick={(e) => e.target === e.currentTarget && close.current()}>
      <div className={"sheet" + (wide ? " sheet-wide" : "")} role="dialog" aria-modal="true" aria-label={label || title} id={id}>
        <div className="sheet-head">
          <h2>{title}</h2>
          <button type="button" className="text-button sheet-close" ref={button} onClick={() => close.current()}>Close</button>
        </div>
        {children}
      </div>
    </div>
  );
}

export function NumberField({ label, value, onCommit, min, max, step = "any", width }) {
  return (
    <label className="field">
      <span>{label}</span>
      <input
        type="number"
        key={value}
        defaultValue={value}
        min={min}
        max={max}
        step={step}
        style={width ? { width } : undefined}
        onBlur={(e) => e.target.value !== String(value) && onCommit(e.target.value)}
        onKeyDown={(e) => e.key === "Enter" && e.target.blur()}
      />
    </label>
  );
}

// A part of a view that is closed at first. The page keeps the state of each part until it is loaded again.
const OPENED = new Map();

export function Disclosure({ id, label, summary, defaultOpen = false, children }) {
  const [open, setOpen] = useState(() => (OPENED.has(id) ? OPENED.get(id) : defaultOpen));
  const toggle = () => {
    OPENED.set(id, !open);
    setOpen(!open);
  };
  return (
    <div className={"disclosure" + (open ? " is-open" : "")} id={id}>
      <button type="button" className="disclosure-head" aria-expanded={open} aria-controls={id + "-body"} onClick={toggle}>
        <span className="disclosure-mark" aria-hidden="true" />
        <span className="disclosure-label">{label}</span>
        {summary ? <span className="disclosure-summary">{summary}</span> : null}
      </button>
      {open ? <div className="disclosure-body" id={id + "-body"}>{children}</div> : null}
    </div>
  );
}

// An on/off control for one option.
export function Switch({ id, label, checked, onChange, disabled }) {
  return (
    <label className={"switch" + (disabled ? " is-disabled" : "")} htmlFor={id}>
      <input id={id} type="checkbox" role="switch" checked={checked} disabled={disabled} onChange={(e) => onChange(e.target.checked)} />
      <span className="switch-track" aria-hidden="true" />
      <span className="switch-label">{label}</span>
    </label>
  );
}

// The name of a model as a link to the paper that first gave the model. ``origin`` comes from the workflow table of the library.
export function ModelLink({ origin, children, label }) {
  if (!origin || !origin.url) return children || null;
  const who = [origin.authors, origin.year ? `(${origin.year})` : ""].filter(Boolean).join(" ");
  return (
    <a className="model-link" href={origin.url} target="_blank" rel="noreferrer" title={`First paper of this model: ${who}`} aria-label={label ? `${label}: ${who}` : undefined} onClick={(e) => e.stopPropagation()}>
      {children || "↗"}
    </a>
  );
}

// The heading of a view: the step (for example "Step 1 of 3"), the title, one sentence and the actions of the view.
export function PageHead({ step, title, lead, actions, children }) {
  return (
    <header className="page-head">
      <div className="page-head-text">
        {step ? <p className="page-step">{step}</p> : null}
        <h1 className="page-title">{title}</h1>
        {lead ? <p className="page-lead">{lead}</p> : null}
        {children}
      </div>
      {actions ? <div className="page-actions">{actions}</div> : null}
    </header>
  );
}

// A part of a view in a box. ``title`` is the heading, ``note`` is a short text next to it and ``actions`` are the
// controls at the end of the heading row. ``flush`` removes the padding of the body, for a table or a list.
export function Panel({ id, title, note, actions, flush, className, children }) {
  const titleId = id && title ? id + "-title" : undefined;
  return (
    <section className={"panel" + (flush ? " panel-flush" : "") + (className ? " " + className : "")} id={id} aria-labelledby={titleId}>
      {title || actions ? (
        <div className="panel-head">
          {title ? <h2 className="panel-title" id={titleId}>{title}</h2> : null}
          {note ? <span className="panel-note">{note}</span> : null}
          {actions ? <div className="panel-actions">{actions}</div> : null}
        </div>
      ) : null}
      <div className="panel-body">{children}</div>
    </section>
  );
}

// A row of key numbers. Each Stat has a label, a value and one optional line of context.
export function Stats({ id, children }) {
  return <dl className="stats" id={id}>{children}</dl>;
}

export function Stat({ label, value, sub, tone }) {
  return (
    <div className={"stat" + (tone ? " stat-" + tone : "")}>
      <dt>{label}</dt>
      <dd className="stat-value">{value}</dd>
      {sub ? <dd className="stat-sub">{sub}</dd> : null}
    </div>
  );
}

// A message in the flow of a view. ``tone``: "info", "ok", "warn" or "bad". ``action`` is { label, onClick } for one button.
export function Callout({ id, tone = "info", title, action, children }) {
  return (
    <div className={"callout callout-" + tone} id={id} role={tone === "bad" ? "alert" : undefined}>
      <div className="callout-text">
        {title ? <p className="callout-title">{title}</p> : null}
        {children ? <div className="callout-body">{children}</div> : null}
      </div>
      {action ? <button type="button" className="button" onClick={action.onClick}>{action.label}</button> : null}
    </div>
  );
}

// The end of a step: the way back on the left and the next step on the right.
// ``back`` and ``next`` are { label, onClick, disabled, title, id }. ``children`` go between them (a status text).
export function StepFooter({ back, next, children }) {
  return (
    <nav className="step-footer" aria-label="Steps of this page">
      {back ? <button type="button" className="button step-back" id={back.id} onClick={back.onClick}>{back.label}</button> : <span />}
      <div className="step-footer-note">{children}</div>
      {next ? <button type="button" className="button primary step-next" id={next.id} disabled={next.disabled} title={next.title} onClick={next.onClick}>{next.label}</button> : null}
    </nav>
  );
}
