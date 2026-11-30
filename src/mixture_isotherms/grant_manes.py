"""Grant–Manes subcritical-vapour predictor using a tabulated characteristic curve."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import logsumexp


def _table(rows, name):
    data = np.asarray(rows, dtype=float)
    if data.ndim != 2 or data.shape[0] < 2 or data.shape[1] != 2:
        raise ValueError(f"{name} must contain at least two coordinate pairs")
    if not np.all(np.isfinite(data)) or np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"{name} must have finite values and increasing coordinates")
    if np.any(data < 0):
        raise ValueError(f"{name} values must be nonnegative")
    return data


def _lookup(value, data, name):
    lower, upper = data[0, 0], data[-1, 0]
    if ((value < lower and not math.isclose(value, lower, rel_tol=1e-12))
            or (value > upper and not math.isclose(value, upper, rel_tol=1e-12))):
        raise ValueError(f"outside the supplied {name} range")
    return float(np.interp(value, data[:, 0], data[:, 1]))


def predict(temperature_K, characteristic_curve, components):
    """Return absolute component loadings (mol/kg) in input order.

    See docs/models/grant-manes.md for units and the required fluid tables.
    The common potential (J/cm³) is solved only inside the supplied curve.
    """
    if not math.isfinite(temperature_K) or temperature_K <= 0 or len(components) < 2:
        raise ValueError("a positive temperature and at least two components are required")
    curve = _table(characteristic_curve, "characteristic curve")
    if np.any(np.diff(curve[:, 1]) > 0):
        raise ValueError("filled volume must decrease or stay constant with increasing potential")

    rt = 8.314462618 * temperature_K
    active = []
    for index, comp in enumerate(components):
        tc, vb, fs, f, p = (comp[key] for key in (
            "critical_temperature_K", "normal_boiling_volume_cm3_mol",
            "saturation_fugacity_bar", "gas_fugacity_bar", "gas_partial_pressure_bar"))
        if not all(map(math.isfinite, (tc, vb, fs, f, p))) or min(tc, vb, fs) <= 0:
            raise ValueError("critical temperature, boiling volume and saturation fugacity must be positive and finite")
        if min(f, p) < 0 or (f == 0) != (p == 0):
            raise ValueError("partial pressure and fugacity must both be positive or both zero")
        if f == 0:
            continue
        if temperature_K >= tc:
            raise ValueError("the supplied saturation construction requires subcritical vapours")
        volumes = _table(comp["saturated_volume_table"], "liquid molar volume table")
        if np.any(volumes[:, 1] <= 0):
            raise ValueError("saturated-liquid molar volumes must be positive")
        active.append((index, math.log(f) - math.log(fs), vb / rt, p, volumes))

    loadings = [0.0] * len(components)
    if not active:
        return loadings

    def balance(potential):
        return float(logsumexp([ratio + potential * scale for _, ratio, scale, _, _ in active]))

    lower, upper = curve[0, 0], curve[-1, 0]
    if balance(lower) > 1e-12 or balance(upper) < -1e-12:
        raise ValueError("mixture potential is outside the supplied characteristic curve")
    if balance(lower) >= 0:
        potential = lower
    elif balance(upper) <= 0:
        potential = upper
    else:
        potential = brentq(balance, lower, upper)
    fractions = [math.exp(ratio + scale * potential) for _, ratio, scale, _, _ in active]
    if any(x == 0 for x in fractions):
        raise ValueError("adsorbed fraction is too small to resolve its reference pressure")
    total_volume = _lookup(potential, curve, "characteristic curve")
    molar_volume = sum(x * _lookup(p / x, volumes, "pseudo-pressure")
                       for x, (_, _, _, p, volumes) in zip(fractions, active))
    for x, (index, *_) in zip(fractions, active):
        loadings[index] = x * total_volume / molar_volume
    return loadings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="JSON state, characteristic curve and fluid tables")
    args = parser.parse_args()
    try:
        with args.input.open(encoding="utf-8") as handle:
            state = json.load(handle)
        q = predict(state["temperature_K"], state["characteristic_curve"], state["components"])
    except (OSError, TypeError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps({"loading_mol_kg": q}))


if __name__ == "__main__":
    main()
