"""Reproduce 24 readings of published MSAM model curves with the supplied coefficients."""

import csv
from pathlib import Path

from mixture_isotherms.adsorbed_solution.msam import MSAMModel, MSAMTemperatureLaw


HERE = Path(__file__).resolve().parent
WALL_FRACTION = 0.2


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def temperature_laws():
    laws = {}
    for row in rows("published-coefficients.csv"):
        # Reconstructed signs are supported by the unary model curves (see README).
        laws[row["component"]] = MSAMTemperatureLaw(
            henry_near_prefactor=abs(float(row["K0_I_printed_mol_kg_bar"])),
            energy_near_J_mol=-abs(float(row["epsilon_I_printed_J_mol"])),
            henry_far_prefactor=abs(float(row["K0_II_printed_mol_kg_bar"])),
            energy_far_J_mol=-abs(float(row["epsilon_II_printed_J_mol"])),
            capacity_intercept=float(row["c_mol_kg"]),
            capacity_slope_per_K=float(row["d_mol_kg_K"]),
            compression_slope=float(row["b_mol_kg_bar"]),
        )
    return laws


def main():
    laws = temperature_laws()
    unary_errors = []
    selectivity_errors = []
    for row in rows("unary-curve-readback.csv"):
        pure = laws[row["component"]].at(float(row["T_K"]))
        prediction = pure.loading(float(row["P_bar_abs"]), WALL_FRACTION)
        unary_errors.append(abs(prediction - float(row["published_curve_q_mol_kg"])))

    for row in rows("mixture-curve-readback.csv"):
        temperature, pressure, y = (float(row[key]) for key in ("T_K", "P_bar_abs", "y_ethane"))
        pure = [laws[gas].at(temperature) for gas in ("methane", "ethane")]
        model = MSAMModel(pure, wall_fraction=WALL_FRACTION)
        methane, ethane = model.predict([pressure * (1 - y), pressure * y])
        selectivity = (ethane / methane) * ((1 - y) / y)
        selectivity_errors.append(abs(selectivity - float(row["published_curve_S_ethane_methane"])))

    print(f"Pure loading, {len(unary_errors)} curve readings: max |difference| = {max(unary_errors):.3f} mol/kg")
    print(f"Selectivity, {len(selectivity_errors)} curve readings: max |difference| = {max(selectivity_errors):.3f}")
    if max(unary_errors) > 0.05 or max(selectivity_errors) > 0.06:
        raise SystemExit("A difference exceeds the graphical reading tolerance.")


if __name__ == "__main__":
    main()
