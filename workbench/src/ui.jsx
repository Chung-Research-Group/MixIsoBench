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

export function Empty({ title, children }) {
  return (
    <div className="empty">
      <p className="empty-title">{title}</p>
      {children ? <p>{children}</p> : null}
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
