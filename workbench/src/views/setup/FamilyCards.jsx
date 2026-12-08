import { ART_BOX, FAMILY_ART } from "./familyArt.js";

// The model families as cards with their schematic, above the workflow list of step 2. A click on a card selects
// each available workflow of the family. A click on a card whose available workflows are all selected clears them.
//   families   Map of a family name to its catalog entries (the workflows of the family)
//   selected   Set of the selected workflow IDs
//   onToggle   onToggle(ids, on) selects (on) or clears the workflows ids
// A family without a schematic (a family that the figure does not have yet) stays in the list only.
export default function FamilyCards({ families, selected, onToggle }) {
  const cards = FAMILY_ART.filter((a) => families.has(a.family));
  if (!cards.length) return null;
  return (
    <div className="fam-cards" role="group" aria-labelledby="fam-cards-title">
      <p className="fam-cards-lead" id="fam-cards-title">
        <span className="fam-cards-name">Model families</span>
        <span className="hint">A click on a family selects its workflows. A second click clears them.</span>
      </p>
      <ul className="fam-grid">
        {cards.map((a) => {
          const items = families.get(a.family);
          const usable = items.filter((c) => !c.missing.length).map((c) => c.workflow);
          const nOn = usable.filter((id) => selected.has(id)).length;
          const nOff = items.length - usable.length;
          const state = !usable.length ? "off" : nOn === 0 ? "none" : nOn === usable.length ? "all" : "some";
          const action = state === "all" ? `Clear the ${usable.length} workflows of ${a.family}` : `Select the ${usable.length} available workflows of ${a.family}`;
          const count = usable.length
            ? `${nOn} of ${usable.length} selected${nOff ? `, ${nOff} not available` : ""}`
            : `${items.length} not available with these data`;
          return (
            <li key={a.family}>
              <button
                type="button"
                className={"fam-card is-" + state}
                data-family={a.family}
                aria-pressed={state === "all" ? "true" : state === "some" ? "mixed" : "false"}
                disabled={!usable.length}
                title={usable.length ? action + "." : `The workflows of ${a.family} need inputs that are not loaded.`}
                onClick={() => onToggle(usable, state !== "all")}
              >
                <span className="fam-card-head">
                  <span className="fam-card-name">{a.family}</span>
                  <span className="fam-check" aria-hidden="true" />
                </span>
                <svg className="fam-art" viewBox={ART_BOX} aria-hidden="true" focusable="false" dangerouslySetInnerHTML={{ __html: a.art }} />
                <span className="fam-card-first">First model: {a.authors}, {a.year}</span>
                <span className="fam-card-count">{count}</span>
              </button>
            </li>
          );
        })}
      </ul>
    </div>
  );
}
