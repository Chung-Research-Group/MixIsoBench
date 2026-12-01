"""Evaluate the two 5A input files at the published affinities.

Run from any directory. The script reads nitta_5a.json and ruthven_5a.json and
calculates an equimolar binary gas at 1 atm. The affinities and the published
model-curve readings are the values in tests/test_zeolite_models.py.
"""

import json
from pathlib import Path

import numpy as np

from mixture_isotherms.lattice.zeolite_models import NittaSurface, RuthvenCage

HERE = Path(__file__).resolve().parent
ATM_BAR = 1.01325
GAS = np.full(2, ATM_BAR / 2)  # Partial pressures in bar at y = 0.5 and 1 atm.


def read(name):
    data = json.loads((HERE / name).read_text(encoding="utf-8"))
    condition, = data["conditions"]
    return data["components"], condition["T_K"], condition["parameters"]


def show(names, q, published):
    x = q[0] / q.sum()
    print(f"  q_{names[0]} = {q[0]:.4f} mol/kg, q_{names[1]} = {q[1]:.4f} mol/kg")
    print(f"  adsorbed fraction of {names[0]} = {x:.3f} (published model curve: {published})")


def main():
    # Nitta et al. (1984), Tables 1 and 2: 5A affinities of O2 and N2 in 1/kPa.
    names, T, parameters = read("nitta_5a.json")
    surface = NittaSurface(**parameters, temperature_K=T)
    q = surface.loadings(np.log(100 * np.array([0.108, 0.412])) + np.log(GAS))
    print(f"Nitta_heterogeneous, 5A, {T:.2f} K, y = 0.5, 1 atm")
    show(names, q, "0.20, Figs. 5 and 6")

    # Ruthven (1984), Table 4.1 at 145 K: Henry constants of CO and N2 per torr.
    names, T, parameters = read("ruthven_5a.json")
    cage = RuthvenCage(**parameters)
    q = cage.loadings(np.log(np.array([50.0, 3.7]) * 760 / ATM_BAR) + np.log(GAS))
    print(f"Ruthven_cage, 5A pellets, {T:g} K, y = 0.5, 1 atm")
    show(names, q, "0.92, Fig. 4.17a")
    print(f"  molecules per cage = {q.sum() / parameters['cage_density_mol_kg']:.1f} (published model curve: 10.9)")


if __name__ == "__main__":
    main()
