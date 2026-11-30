"""Small, reproducible teaching dataset generated from two independent Langmuir sites."""

import csv
from io import StringIO


def synthetic_inputs():
    # Each tuple is (capacity in mol/kg, component A affinity, component B affinity in bar^-1).
    sites = ((1.6, 8.0, 0.4), (0.8, 0.12, 3.0))

    def uptake(f_a, f_b):
        q_a = q_b = 0.0
        for capacity, b_a, b_b in sites:
            den = 1 + b_a * f_a + b_b * f_b
            q_a += capacity * b_a * f_a / den
            q_b += capacity * b_b * f_b / den
        return q_a, q_b

    def csv_bytes(fields, records):
        stream = StringIO()
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(records)
        return stream.getvalue().encode("utf-8")

    def pure(gas):
        rows = []
        for fugacity in (0.001,0.003,0.01,0.03,0.1,0.3,0.6,1,2,4,8,16,32,64):
            q = uptake(fugacity, 0)[0] if gas == "A" else uptake(0, fugacity)[1]
            rows.append(("Synthetic", gas, 300, fugacity, q))
        return csv_bytes(("material","component","T_K","f_bar","q_mol_kg"), rows)

    def binary(prefix, y_values):
        rows = [("Synthetic", "A", "B", f"{prefix}-{i}", 300, 1.0, y, *uptake(y, 1-y))
                for i, y in enumerate(y_values, 1)]
        return csv_bytes(("material","component_1","component_2","state_id","T_K",
                          "P_bar_abs","y1","q1_ref_mol_kg","q2_ref_mol_kg"), rows)

    return {
        "pure_1": pure("A"),
        "pure_2": pure("B"),
        "states": binary("evaluation", (0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 0.90)),
        "calibration": binary("fit", (0.04, 0.13, 0.20, 0.33, 0.45, 0.58, 0.71, 0.84, 0.96)),
    }
