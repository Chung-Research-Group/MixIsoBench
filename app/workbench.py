"""Local browser interface for MixIsoBench's existing predict command."""

from argparse import Namespace
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory

import altair as alt
import pandas as pd
import streamlit as st

from demo import synthetic_inputs
from mixture_isotherms.cli import CHEN, catalog, run_predictions


DEFAULT_WORKFLOWS = ["IAST_JS", "RAST_DSL_mNRTL", "RAST_DSL_SPD"]
INPUT_LABELS = {
    "pure_1": "Pure isotherm, component 1",
    "pure_2": "Pure isotherm, component 2",
    "states": "Mixture conditions for evaluation",
    "calibration": "Binary calibration data (optional)",
}


def calculate(inputs, workflows, ratios, site_capacity=None, vacancy_capacity=None, uniquac_volume=None, uniquac_surface=None):
    """Call the same entry point used by the CLI and return its unmodified CSV output."""
    with TemporaryDirectory(prefix="mixisobench-") as tmp:
        folder = Path(tmp)
        paths = {}
        for key, content in inputs.items():
            if content is not None:
                suffix = ".json" if key in ("gbet", "wilkins") else ".csv"
                paths[key] = folder / (key + suffix)
                paths[key].write_bytes(content)
        output, comparison = folder / "predictions.csv", folder / "comparison.csv"
        run_predictions(Namespace(pure_1=paths["pure_1"], pure_2=paths["pure_2"],
                                  states=paths["states"], calibration=paths.get("calibration"),
                                  workflow=workflows, area_ratios=ratios, site_capacity=site_capacity,
                                  vacancy_capacity=vacancy_capacity, gbet_input=paths.get("gbet"),
                                  wilkins_decision=paths.get("wilkins"),
                                  uniquac_volume=uniquac_volume, uniquac_surface=uniquac_surface,
                                  output=output, summary=None, comparison=comparison))
        return output.read_bytes(), comparison.read_bytes()


def composition_plot(data):
    temp = st.selectbox("Temperature (K)", sorted(data["T_K"].unique()))
    at_temp = data[data.T_K == temp]
    pressure = st.selectbox("Absolute pressure (bar)", sorted(at_temp.P_bar_abs.unique()))
    section = at_temp[at_temp.P_bar_abs == pressure].copy()
    c1, c2 = section[["component_1", "component_2"]].iloc[0].astype(str)
    quantity = st.selectbox("Quantity", ["q1", "q2", "x1", "x2"],
                            format_func=dict(q1=f"{c1} loading (mol/kg)", q2=f"{c2} loading (mol/kg)",
                                             x1=f"{c1} adsorbed mole fraction", x2=f"{c2} adsorbed mole fraction").get)
    is_fraction = quantity.startswith("x")
    predicted = quantity + ("_pred" if is_fraction else "_pred_mol_kg")
    series = section[["y1", "workflow", "status", "outside_pure_range", predicted]].rename(
        columns={predicted: "value", "workflow": "series"}).dropna(subset=["value"])
    series["support"] = series["outside_pure_range"].map({True: "Extrapolated", False: "Within pure range"})
    reference = section.drop_duplicates("state_id").copy()
    if is_fraction:
        total = reference.q1_ref_mol_kg + reference.q2_ref_mol_kg
        reference["value"] = reference[("q1" if quantity == "x1" else "q2") + "_ref_mol_kg"] / total.where(total > 0)
    else:
        reference["value"] = reference[quantity + "_ref_mol_kg"]
    reference["series"], reference["support"] = "Reference", "Reference"
    fields = ["y1", "series", "value", "support"]
    points = pd.concat([series[fields], reference.dropna(subset=["value"])[fields]], ignore_index=True)
    if points.empty:
        st.info("No values are available for this quantity at the selected conditions.")
        return
    gas = c1 if quantity.endswith("1") else c2
    axis = f"{gas} adsorbed mole fraction" if is_fraction else f"{gas} loading (mol/kg)"
    chart = alt.Chart(points).mark_point(size=80).encode(
        x=alt.X("y1:Q", title=f"Gas-phase mole fraction of {c1}", scale=alt.Scale(domain=[0, 1])),
        y=alt.Y("value:Q", title=axis),
        color=alt.Color("series:N", title="Series"),
        shape=alt.Shape("support:N", title="Pure-data support",
                        scale=alt.Scale(domain=["Within pure range","Extrapolated","Reference"],
                                        range=["circle","triangle-up","cross"])),
        tooltip=["series:N", "y1:Q", "value:Q", "support:N"],
    ).properties(height=280)
    st.altair_chart(chart, use_container_width=True)


def main():
    st.set_page_config(page_title="MixIsoBench", layout="wide")
    st.title("MixIsoBench")
    st.write("Fit binary adsorption models to two pure isotherms and compare their predictions at the same gas-mixture conditions.")
    source = st.radio("Input data", ["Synthetic example", "Upload CSV files"], horizontal=True)
    if source == "Synthetic example":
        inputs = synthetic_inputs()
        st.caption("Two simulated Langmuir sites, components A and B, 300 K and 1 bar. Nine compositions are used for calibration and seven others for evaluation.")
        with st.expander("Download example input tables"):
            for key, col in zip(INPUT_LABELS, st.columns(4)):
                col.download_button(key + ".csv", inputs[key], key + ".csv", "text/csv")
    else:
        st.caption("Use absolute pressure in bar, absolute loading in mol/kg and gas-phase mole fraction of component 1. The gas phase is ideal.")
        inputs = {}
        columns = st.columns(2)
        for index, (key, label) in enumerate(INPUT_LABELS.items()):
            upload = columns[index % 2].file_uploader(label, type="csv", key=key)
            inputs[key] = upload.getvalue() if upload is not None else None
        with st.expander("CSV column names"):
            st.markdown("Pure isotherms: `T_K, f_bar, q_mol_kg`. Optional labels: `material, component`.")
            st.markdown("Mixture conditions: `T_K, P_bar_abs, y1`. Optional reference loadings: `q1_ref_mol_kg, q2_ref_mol_kg, q_total_ref_mol_kg`.")
            st.markdown("Calibration uses the same state columns and requires both component loadings. Use different compositions, pressures or temperatures for evaluation.")
    registry = catalog()
    family_order = list(dict.fromkeys(row["model_family"] for row in registry.values()))
    grouped = sorted(registry, key=lambda key: (family_order.index(registry[key]["model_family"]),
                                                registry[key]["model_form"],
                                                int(registry[key]["row"] or 0)))
    selected = st.multiselect("Workflows", grouped, default=DEFAULT_WORKFLOWS)
    with st.expander("Models, fitting choices and sources"):
        catalog_rows = []
        for key in grouped:
            row = registry[key]
            catalog_rows.append({
                "Type": row["model_family"], "Model": row["model_form"],
                "Workflow": key, "Fit": row["fit"], "Year": row["origin_year"],
                "Source": row["origin_url"], "Attribution": row["provenance"],
                "Binary fit": row["binary_calibration"] == "true",
                "Area ratios": row["area_ratios_required"] == "true",
                "Site capacity": row.get("site_capacity_required") == "true",
                "Vacancy capacity": row.get("vacancy_capacity_required") == "true",
                "Dew state": row.get("vle_required") == "true",
                "UNIQUAC volume and surface": row.get("uniquac_structure_required") == "true",
            })
        st.dataframe(catalog_rows, hide_index=True, column_config={
            "Source": st.column_config.LinkColumn("Source", display_text="Paper"),
        })
    ratio_text = ""
    if CHEN.intersection(selected):
        ratio_text = st.text_input("Molecular-area ratios for the Chen models",
                                   help="Enter two positive dimensionless values in component order, separated by a space. Leave empty if unknown.")
    capacity_text = ""
    vacancy_text = ""
    volume_text = surface_text = ""
    if "RAST_T_Sochard_UNIQUAC" in selected:
        volume_text = st.text_input("UNIQUAC volume parameters (r₁ r₂)", help="Dimensionless values in gas component order.")
        surface_text = st.text_input("UNIQUAC surface parameters (q₁ q₂)", help="Dimensionless values in gas component order.")
    if "gBET_VLE" in selected:
        upload = st.file_uploader("gBET parameters and vapor–liquid dew points", type="json", key="gbet")
        inputs["gbet"] = upload.getvalue() if upload is not None else None
    if "RAST_DSL_SPD_aNRTL" in selected:
        vacancy_text = st.text_input("Reference capacity of the empty surface (mol/kg)", help="Used to set the spreading-pressure scale in SPD-aNRTL.")
    if "CAMT_GM" in selected:
        capacity_text = st.text_input("Shared site capacity for CAMT (mol/kg)",
                                      help="Use the molar inventory of singly occupied adsorption sites accessible to both gases.")
    if "Wilkins_selected" in selected:
        decision = st.file_uploader("Wilkins assessment for one temperature (optional)", type=["json"],
                                    help="Leave empty to select the pure forms by AICc. Separate binary calibration can select the site pairing.")
        inputs["wilkins"] = decision.getvalue() if decision is not None else None
    calibration_needed = ("Wilkins_selected" in selected or
                          any(registry[key]["binary_calibration"].lower() == "true" for key in selected))
    if not calibration_needed:
        inputs["calibration"] = None
    signature = (source, tuple(selected), ratio_text, capacity_text, vacancy_text, volume_text, surface_text,
                 tuple(sha256(value).digest() if value is not None else None for value in inputs.values()))
    if st.button("Calculate predictions", type="primary", disabled=not selected):
        if any(inputs[key] is None for key in ("pure_1", "pure_2", "states")):
            st.error("Supply two pure isotherms and a mixture evaluation table.")
            return
        try:
            ratios = [float(x) for x in ratio_text.split()] if ratio_text.strip() else None
            if ratios is not None and len(ratios) != 2:
                raise ValueError("Enter two molecular-area ratios.")
            with st.spinner("Fitting and evaluating the selected models…"):
                result = calculate(inputs, selected, ratios, float(capacity_text) if capacity_text.strip() else None,
                                   float(vacancy_text) if vacancy_text.strip() else None,
                                   [float(v) for v in volume_text.split()] or None,
                                   [float(v) for v in surface_text.split()] or None)
        except (ValueError, OSError) as exc:
            st.error(str(exc))
            return
        st.session_state["prediction_result"] = (signature, result)
    saved = st.session_state.get("prediction_result")
    if saved is None or saved[0] != signature:
        return
    predictions, comparison = saved[1]
    rows = pd.read_csv(BytesIO(predictions))
    st.subheader("Equilibrium predictions")
    composition_plot(rows)
    st.caption("Extrapolated predictions use pure-isotherm inputs beyond their supplied range. Talu SPD gives adsorbed mole fractions only at a calibrated pressure.")
    visible = ["state_id","workflow","T_K","P_bar_abs","y1","status","outside_pure_range",
               "q1_pred_mol_kg","q2_pred_mol_kg","x1_pred","x2_pred","detail"]
    if "Wilkins_selected" in selected:
        visible += ["wilkins_pure_models", "wilkins_pairing", "wilkins_selection_basis", "wilkins_candidates"]
    st.dataframe(rows[visible], hide_index=True)
    st.download_button("Download predictions", predictions, "predictions.csv", "text/csv")
    scores = pd.read_csv(BytesIO(comparison))
    held_out = scores[(scores.quantity == "component_mean") & (scores.n_mae > 0)]
    if not held_out.empty:
        st.subheader("Component loading errors")
        st.caption("Errors use the same held-out, in-range observations for each eligible loading model and weight the two gases equally.")
        st.dataframe(held_out[["workflow","n_mae","mae_mol_kg","n_mape","mape_pct"]], hide_index=True)
        st.download_button("Download common-condition scores", comparison, "comparison.csv", "text/csv")


if __name__ == "__main__":
    main()
