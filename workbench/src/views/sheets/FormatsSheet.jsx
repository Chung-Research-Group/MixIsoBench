import { useEffect, useRef } from "react";
import { Tag } from "../../shared/ui.jsx";

// The layout of each table that the page reads. The samples and the templates are rows of the synthetic example.
export const TABLES = [
  {
    key: "pure",
    title: "Pure-component isotherm 1 and 2",
    required: true,
    use: "One table for each gas. A table can have more than one temperature.",
    columns: [
      ["T_K", "K", "Temperature"],
      ["f_bar", "bar", "Fugacity of the pure gas. For an ideal gas, this is the pressure."],
      ["q_mol_kg", "mol/kg", "Absolute loading. 1 mol/kg is 1 mmol/g."],
      ["material, component", "", "Optional names"],
    ],
    sample: "T_K,f_bar,q_mol_kg\n300,0.01,0.0576\n300,0.03,0.155\n300,0.1,0.385",
    template: "material,component,T_K,f_bar,q_mol_kg\nmy material,CO2,300,0.01,0.0576\nmy material,CO2,300,0.03,0.155\n",
    file: "pure_isotherm_template.csv",
  },
  {
    key: "states",
    title: "Binary data",
    use: "The binary data points for the predictions. If the table has measured loadings, the page ranks the workflows.",
    columns: [
      ["T_K", "K", "Temperature. The two pure-component tables must have this temperature."],
      ["P_bar_abs", "bar", "Total pressure of the two gases"],
      ["y1", "", "Gas mole fraction of component 1"],
      ["q1_ref_mol_kg, q2_ref_mol_kg", "mol/kg", "Optional measured loadings of the two gases"],
      ["q_total_ref_mol_kg", "mol/kg", "Optional measured total loading"],
      ["state_id", "", "Optional name of the data point"],
    ],
    sample: "T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\n300,1,0.15,0.327,0.370\n300,2,0.35,0.686,0.266",
    template: "state_id,T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\nstate-1,300,1,0.15,0.327,0.370\nstate-2,300,2,0.35,0.686,0.266\n",
    file: "binary_states_template.csv",
  },
  {
    key: "calibration",
    title: "Binary calibration",
    use: "Binary data points with the two measured loadings. The workflows with the tag binary fit their interaction parameters to these data points. Do not use the same data points in the Binary data table.",
    columns: [["T_K, P_bar_abs, y1, q1_ref_mol_kg, q2_ref_mol_kg", "", "As in the Binary data table. The two loadings are necessary."]],
    sample: "T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\n300,0.08,0.15,0.0638,0.0706\n300,0.15,0.8,0.422,0.0208",
    template: "state_id,T_K,P_bar_abs,y1,q1_ref_mol_kg,q2_ref_mol_kg\nfit-1,300,0.08,0.15,0.0638,0.0706\nfit-2,300,0.15,0.8,0.422,0.0208\n",
    file: "binary_calibration_template.csv",
  },
];

export default function FormatsSheet({ onSave, onClose }) {
  const close = useRef(null);
  const latest = useRef(onClose);
  useEffect(() => {
    latest.current = onClose;
  }, [onClose]);
  useEffect(() => {
    const onKey = (event) => event.key === "Escape" && latest.current();
    window.addEventListener("keydown", onKey);
    // The sheet takes the focus, so that the keyboard starts in the sheet. When the sheet closes, the focus goes back.
    const before = document.activeElement;
    if (close.current) close.current.focus();
    return () => {
      window.removeEventListener("keydown", onKey);
      if (before && before.focus) before.focus();
    };
  }, []);
  return (
    <div className="sheet-backdrop" onClick={(e) => e.target === e.currentTarget && onClose()}>
      <div className="sheet sheet-wide" role="dialog" aria-modal="true" aria-labelledby="formats-title" id="formats">
        <div className="sheet-head">
          <h2 id="formats-title">Table formats</h2>
          <button type="button" className="text-button" ref={close} onClick={onClose}>Close</button>
        </div>
        <p>Each table is a CSV file with a header line. The column order is free. More columns are permitted.</p>
        {TABLES.map((table) => (
          <section key={table.key} className="format" aria-labelledby={`format-${table.key}`}>
            <h3 className="row-title format-title" id={`format-${table.key}`}>
              {table.title}
              <Tag>{table.required ? "required" : "optional"}</Tag>
            </h3>
            <p>{table.use}</p>
            <div className="format-wrap">
              <table className="grid-table format-columns">
                <thead>
                  <tr>
                    <th scope="col">Column</th>
                    <th scope="col">Unit</th>
                    <th scope="col">Content</th>
                  </tr>
                </thead>
                <tbody>
                  {table.columns.map(([name, unit, text]) => (
                    <tr key={name}>
                      <td><code>{name}</code></td>
                      <td>{unit}</td>
                      <td>{text}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <pre className="sample" aria-label={`Sample of the ${table.title} table`}>{table.sample}</pre>
            {table.template ? <button type="button" className="button" onClick={() => onSave(table.file, table.template)}>Download template</button> : null}
          </section>
        ))}
        <section className="format" aria-labelledby="format-aif">
          <h3 className="row-title format-title" id="format-aif">AIF files</h3>
          <p>
            The page also reads Adsorption Information Files (AIF, data names of version 1.0.0). For a pure-component isotherm, select one AIF file for each temperature. The page uses the adsorption branch and changes the units to bar and mol/kg. It reads Pa, kPa, MPa, bar, mbar, atm, torr and psi, and mol/kg, mmol/g, cm3(STP)/g, mg/g and g/g. A mixture AIF with two components can be the Binary data table.
          </p>
        </section>
      </div>
    </div>
  );
}
