"""Write the MixIsoBench tables of this folder from the supplementary workbook of the source paper.

Source: T. T. T. Nguyen, J.-B. Lin, G. K. H. Shimizu, A. Rajendran, "Separation of CO2 and N2 on a
hydrophobic metal organic framework CALF-20", Chem. Eng. J. 442 (2022) 136263,
https://doi.org/10.1016/j.cej.2022.136263, supplementary file mmc2.xlsx.

Usage: python from_supplementary.py mmc2.xlsx [output folder]

The script needs openpyxl. It changes units and layout only:
  - temperature in K is the temperature label in degrees Celsius plus 273.15;
  - 1 mmol/g is 1 mol/kg;
  - the fugacity of a pure gas is its pressure (ideal gas, 6 bar or less).
It leaves out the rows that MixIsoBench cannot read: zero pressure, and four negative N2 loadings at 80 C.
The binary data points get the temperature of the 25 C pure isotherms. README.md gives the reason.
validation_22C.csv has the same states at 295.15 K, for a fit with a temperature term.
"""
import csv
import re
import sys
from pathlib import Path

import openpyxl

MATERIAL = "structured CALF-20"
HEAD = re.compile(r"^\s*([Pq])\s+(CO2|N2)\s+(\d+)C\s*\[(bar|mmol/g)\]\s*$")
BINARY_T_K = 298.15          # label of the pure isotherms that the binary data points use; measured at about 22 C
MEASURED_T_K = 295.15        # temperature of the breakthrough experiments, for a fit with a temperature term
BINARY_P_BAR = 0.97


def isotherms(book):
    """{(gas, method, temperature in C): [(pressure in bar, loading in mmol/g), ...]} from sheets Fig.2a to Fig.2c."""
    found = {}
    for name in ("Fig.2a", "Fig.2b", "Fig.2c"):
        rows = [list(r) for r in book[name].iter_rows(values_only=True)]
        head = next(n for n, r in enumerate(rows) if any(isinstance(c, str) and HEAD.match(c) for c in r))
        method = None
        for col, cell in enumerate(rows[head]):
            above = rows[head - 1][col] if col < len(rows[head - 1]) else None
            if isinstance(above, str) and above.strip():
                method = above.strip()
            match = HEAD.match(cell) if isinstance(cell, str) else None
            if not match or match.group(1) != "P":
                continue
            partner = HEAD.match(rows[head][col + 1])
            if not partner or partner.group(1) != "q" or partner.group(2, 3) != match.group(2, 3):
                raise ValueError(f"{name}: column {col + 2} is not the loading of column {col + 1}")
            kind = "volumetric" if method.startswith("ASAP") else "gravimetric" if method.startswith("MSB") else "breakthrough"
            points = [(float(r[col]), float(r[col + 1])) for r in rows[head + 1:]
                      if col + 1 < len(r) and r[col] is not None and r[col + 1] is not None]
            key = (match.group(2), kind, int(match.group(3)))
            if key in found:
                raise ValueError(f"{name}: a second block for {key}")
            found[key] = points
    return found


def write_pure(path, gas, curves):
    """curves: {temperature in C: points}. Returns the number of rows left out."""
    dropped = 0
    with open(path, "w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["material", "component", "T_K", "f_bar", "q_mol_kg"])
        for celsius in sorted(curves):
            for pressure, loading in curves[celsius]:
                if pressure <= 0 or loading < 0:
                    dropped += 1
                    continue
                writer.writerow([MATERIAL, gas, f"{celsius + 273.15:.2f}", f"{pressure:.10g}", f"{loading:.10g}"])
    return dropped


def write_binary(path, book, temperature=BINARY_T_K):
    rows = [list(r) for r in book["Fig.7"].iter_rows(values_only=True)]
    head = next(n for n, r in enumerate(rows) if r and isinstance(r[0], str) and r[0].strip() == "yCO2")
    points = sorted((float(r[0]), float(r[1]), float(r[2])) for r in rows[head + 1:] if r and r[0] is not None)
    with open(path, "w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["material", "component_1", "component_2", "state_id", "T_K", "P_bar_abs", "y1",
                         "q1_ref_mol_kg", "q2_ref_mol_kg"])
        for y, q1, q2 in points:
            writer.writerow([MATERIAL, "CO2", "N2", f"dcb-{round(100 * y):02d}", f"{temperature:.2f}", BINARY_P_BAR,
                             f"{y:.10g}", f"{q1:.10g}", f"{q2:.10g}"])
    return len(points)


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit("Usage: python from_supplementary.py mmc2.xlsx [output folder]")
    book = openpyxl.load_workbook(sys.argv[1], data_only=True, read_only=True)
    out = Path(sys.argv[2] if len(sys.argv) > 2 else Path(__file__).parent)
    out.mkdir(parents=True, exist_ok=True)
    found = isotherms(book)
    for gas, number in (("CO2", 1), ("N2", 2)):
        for kind, suffix in (("volumetric", ""), ("gravimetric", "_gravimetric")):
            curves = {celsius: points for (g, k, celsius), points in found.items() if g == gas and k == kind}
            dropped = write_pure(out / f"pure_{number}{suffix}.csv", gas, curves)
            print(f"pure_{number}{suffix}.csv: {gas}, {kind}, {sorted(curves)} C, "
                  f"{sum(map(len, curves.values())) - dropped} rows, {dropped} left out")
    print(f"validation.csv: {write_binary(out / 'validation.csv', book)} binary data points")
    count = write_binary(out / "validation_22C.csv", book, MEASURED_T_K)
    print(f"validation_22C.csv: {count} binary data points at {MEASURED_T_K} K")


if __name__ == "__main__":
    main()
