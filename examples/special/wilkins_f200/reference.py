"""Rebuild the F-200 calculation check from Wilkins et al. (2025), Tables 7 and 8.

Run from any directory. The pure CSVs sample the published fits. The ideal-gas
state coordinates are from BISON-20's tabulation of Li et al. (2009), Table S8.
The two equations here are independent of MixIsoBench's implementation.
"""

import csv
from math import exp
from pathlib import Path

HERE = Path(__file__).resolve().parent
T = 303.15
R = 8.31446261815324
Q = (0.824, 5.938)  # CO2 capacities, mol/kg. Their sum is the water capacity.
# Table 7: (prefactor, positive tabulated -Delta U), m³/mol and J/mol.
def affinity(prefactor, minus_delta_u):
    return prefactor * exp(minus_delta_u / (R * T)) * 1e5 / (R * T)


CO2_S = (affinity(8.815e-7, 30487), affinity(5.993e-9, 29766))
WATER_S = affinity(1.001e-12, 75028)
WATER_L = affinity(4.031e-8, 40980)

# ID, total pressure (bar), CO2 gas mole fraction. Keep source state precision for calculation.
STATES = [
    ("S8-3739", 1.023053656858895, 0.99823698703699204),
    ("S8-3742", 1.0403785260186278, 0.9816138784680325),
    ("S8-3744", 1.0559200404808302, 0.96716603610909524),
]


def write(name, header, rows):
    with (HERE / name).open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def mixture(pressures, pairing):
    p, h = pressures
    co2, water = 0., 0.
    for k in range(2):
        # For PP/PN the single water site is active on only one CO2 site.
        active = pairing == "EES" or k == (0 if pairing == "PP" else 1)
        s, l = (WATER_S, WATER_L) if active else (0., 0.)
        w_capacity = (Q[k] if pairing == "EES" else sum(Q)) if active else 0.
        # Table 2, with l_CO2=0 for each CO2 Langmuir site.
        first = 1 - l*h
        second = first + CO2_S[k]*p + s*h
        co2 += Q[k] * CO2_S[k] * p / second
        water += w_capacity * h * (s + l*CO2_S[k]*p) / (first * second)
    return co2, water


def main():
    for species, low, high in (("CO2", 0.005, 1.057), ("H2O", 0.0005, 0.03744)):
        rows = []
        for i in range(31):
            p = low * (high/low)**(i/30)
            if species == "CO2":
                q = sum(cap * b * p/(1+b*p) for cap, b in zip(Q, CO2_S))
            else:
                q = sum(Q)*WATER_S*p/((1-WATER_L*p)*(1+(WATER_S-WATER_L)*p))
            rows.append(("F-200", species, T, format(p, ".14g"), format(q, ".14g")))
        write("pure_" + species + ".csv", ("material", "component", "T_K", "f_bar", "q_mol_kg"), rows)
    write("states.csv", ("material", "state_id", "T_K", "P_bar_abs", "y1"),
          [("F-200", sid, T, p, y) for sid, p, y in STATES])
    rows = []
    for sid, p, y in STATES:
        for pairing in ("PP", "PN", "EES"):
            q1, q2 = mixture((p*y, p*(1-y)), pairing)
            rows.append((sid, pairing, format(q1, ".10g"), format(q2, ".10g")))
    write("published_parameter_predictions.csv", ("state_id", "pairing", "q_CO2_mol_kg", "q_H2O_mol_kg"), rows)


if __name__ == "__main__":
    main()
