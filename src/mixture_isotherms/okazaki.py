"""Okazaki, Tamon & Toei (1978), wet activated carbon, DOI 10.1252/jcej.11.209."""

import argparse
import csv
from dataclasses import asdict, dataclass
from math import inf, isclose, isfinite, log
from pathlib import Path

import numpy as np


def kelvin_radius_nm(relative_pressure, temperature_K, tension_N_m, liquid_cm3_mol,
                     contact_cosine):
    """Eqs. 6/8 for a cylindrical pore, given p/p* and liquid properties at T."""
    values = (relative_pressure, temperature_K, tension_N_m, liquid_cm3_mol, contact_cosine)
    if not all(isfinite(v) for v in values):
        raise ValueError("Kelvin inputs must be finite.")
    if min(temperature_K, tension_N_m, liquid_cm3_mol) <= 0 or not 0 < contact_cosine <= 1:
        raise ValueError("Require positive T, surface tension, molar volume and cos(theta) in (0,1].")
    if not 0 <= relative_pressure <= 1:
        raise ValueError("Relative pressure must be in [0,1].")
    if relative_pressure == 0:
        return 0.0
    if relative_pressure == 1:
        return inf
    return (-2e3 * tension_N_m * liquid_cm3_mol * contact_cosine
            / (8.31446261815324 * temperature_K * log(relative_pressure)))


def wet_area_fraction(radius_edges_nm, cumulative_volume_cm3_g, condensed_volume_cm3_g):
    """Eq. 7. Convert filled volume to the fraction of cylindrical pore area wetted."""
    radius = np.asarray(radius_edges_nm, dtype=float)
    volumes = np.asarray(cumulative_volume_cm3_g, dtype=float)
    if (radius.ndim != 1 or len(radius) < 2 or radius.shape != volumes.shape
            or not np.all(np.isfinite(radius)) or not np.all(np.isfinite(volumes))):
        raise ValueError("Provide equal-length finite vectors of pore radii and volumes.")
    increments = np.diff(volumes)
    if (radius[0] < 0 or np.any(np.diff(radius) <= 0) or volumes[0] != 0
            or volumes[-1] <= 0 or np.any(increments < 0)):
        raise ValueError("Radii must increase and cumulative pore volume must increase from zero.")
    if not isfinite(condensed_volume_cm3_g) or not 0 <= condensed_volume_cm3_g <= volumes[-1]:
        raise ValueError("Condensed volume is outside the measured pore-volume curve.")
    midpoints = (radius[:-1] + radius[1:]) / 2
    filled = np.clip(condensed_volume_cm3_g - volumes[:-1], 0., increments)
    return float(np.sum(filled / midpoints) / np.sum(increments / midpoints))


def _curve_at(curve, x, name):
    abscissas, ordinates = (np.asarray(column, dtype=float) for column in curve)
    if (abscissas.ndim != 1 or len(abscissas) < 2 or abscissas.shape != ordinates.shape
            or not (np.isfinite(abscissas).all() and np.isfinite(ordinates).all())
            or np.any(np.diff(abscissas) <= 0) or np.any(np.diff(ordinates) < 0)
            or min(abscissas[0], ordinates[0]) < 0):
        raise ValueError(f"{name} requires ordered, nonnegative equilibrium measurements.")
    if not abscissas[0] <= x <= abscissas[-1]:
        raise ValueError(f"Value {x:g} lies outside the supplied {name}.")
    return float(np.interp(x, abscissas, ordinates))


def condensate_from_curves(*, soluble, branch, solvent_bar, water_bar, water_sat_bar,
                            water_desorption, area_by_volume, water_adsorption=None,
                            mixture_bubble_bar=None, water_to_mixture_tension_volume_ratio=None):
    """Return (Vc, Sc/ST) from equilibrium and pore curves on the specified branch.

    Water curves tabulate condensed volume (cm3/g) against p/psat.
    Area data tabulate wet-area fraction against filled volume (cm3/g).
    The supplied bubble pressure matches the component ratio of the two vapours.
    """
    if not isinstance(soluble, bool) or branch not in {"adsorption", "desorption"}:
        raise ValueError("Supply solvent solubility class and adsorption or desorption.")
    if (not all(isfinite(p) for p in (solvent_bar, water_bar, water_sat_bar))
            or min(solvent_bar, water_bar) < 0 or water_sat_bar <= 0):
        raise ValueError("Partial pressures must be finite and nonnegative, water saturation positive.")
    if soluble:
        # Set the mixture Kelvin radius (Eq. 8) equal to the calibration
        # radius of desorbing water (Eq. 6), with the same contact angle.
        ratio = water_to_mixture_tension_volume_ratio
        if (mixture_bubble_bar is None or ratio is None or not isfinite(mixture_bubble_bar)
                or not isfinite(ratio) or min(mixture_bubble_bar, ratio) <= 0):
            raise ValueError("A soluble solvent needs its mixture bubble pressure and surface-tension–volume ratio.")
        relative = (solvent_bar + water_bar) / mixture_bubble_bar
        if not 0 <= relative <= 1:
            raise ValueError("The solvent and water vapours exceed the supplied mixture bubble pressure.")
        equivalent_humidity = relative**ratio
        curve = water_desorption
    else:
        equivalent_humidity = water_bar / water_sat_bar
        if equivalent_humidity > 1:
            raise ValueError("Water vapour exceeds its supplied saturation pressure.")
        curve = water_adsorption if branch == "adsorption" else water_desorption
        if curve is None:
            raise ValueError("An insoluble solvent requires the actual water branch for this process.")
    volume = _curve_at(curve, equivalent_humidity, "water pore-filling curve")
    area = _curve_at(area_by_volume, volume, "area versus pore volume curve")
    if area > 1:
        raise ValueError("The measured wet-area fraction exceeds one.")
    return volume, area


@dataclass(frozen=True)
class Loadings:
    dry_surface_solvent_g_g: float
    dissolved_solvent_g_g: float
    wet_surface_solvent_g_g: float
    q_solvent_g_g: float
    q_water_g_g: float
    q_solvent_mol_kg: float
    q_water_mol_kg: float


def loadings(*, pure_solvent_g_g, liquid_isotherm_g_g, condensed_volume_cm3_g,
             wet_area_fraction, liquid_solvent_volume_fraction, solvent_density_g_cm3,
             water_density_g_cm3, solvent_molar_mass_g_mol):
    """Eqs. 1–5. Equilibrium inputs describe one state on one capillary branch."""
    if not all(isfinite(v) for v in (pure_solvent_g_g, liquid_isotherm_g_g,
            condensed_volume_cm3_g, wet_area_fraction, liquid_solvent_volume_fraction,
            solvent_density_g_cm3, water_density_g_cm3, solvent_molar_mass_g_mol)):
        raise ValueError("State quantities must be finite.")
    if min(pure_solvent_g_g, liquid_isotherm_g_g, condensed_volume_cm3_g) < 0:
        raise ValueError("Loadings and condensed pore volume must be nonnegative.")
    if min(solvent_density_g_cm3, water_density_g_cm3, solvent_molar_mass_g_mol) <= 0:
        raise ValueError("Liquid densities and solvent molar mass must be positive.")
    if not 0 <= wet_area_fraction <= 1 or not 0 <= liquid_solvent_volume_fraction <= 1:
        raise ValueError("The wetted area and liquid solvent volume fractions must be in [0,1].")
    if (wet_area_fraction == 0) != (condensed_volume_cm3_g == 0):
        raise ValueError("A dry pore area requires zero condensed pore volume, and conversely.")

    dry = pure_solvent_g_g * (1 - wet_area_fraction)
    wet = liquid_isotherm_g_g * wet_area_fraction
    adsorbed_volume = wet / solvent_density_g_cm3
    if (adsorbed_volume > condensed_volume_cm3_g
            and not isclose(adsorbed_volume, condensed_volume_cm3_g, rel_tol=1e-13)):
        raise ValueError("Wet-surface solvent occupies more than the supplied condensed pore volume.")
    free_volume = max(0., condensed_volume_cm3_g - adsorbed_volume)
    dissolved = solvent_density_g_cm3 * liquid_solvent_volume_fraction * free_volume
    # Eq. 4 subtracts the volumes of both adsorbed and dissolved solvent.
    water = water_density_g_cm3 * (1 - liquid_solvent_volume_fraction) * free_volume
    solvent = dry + dissolved + wet
    return Loadings(dry, dissolved, wet, solvent, water, 1000 * solvent / solvent_molar_mass_g_mol,
                    1000 * water / 18.01528)


STATE_INPUTS = (
    "pure_solvent_g_g", "liquid_isotherm_g_g", "condensed_volume_cm3_g", "wet_area_fraction",
    "liquid_solvent_volume_fraction", "solvent_density_g_cm3", "water_density_g_cm3",
    "solvent_molar_mass_g_mol",
)


def run(states, out):
    states, out = Path(states), Path(out)
    if states.resolve() == out.resolve():
        raise ValueError("Use distinct input and output CSV files.")
    results = []
    with states.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle)
        fields = rows.fieldnames or []
        required = {*STATE_INPUTS, "state_id", "branch"}
        if required.difference(fields):
            raise ValueError("Missing CSV columns: " + ", ".join(sorted(required.difference(fields))))
        if len(fields) != len(set(fields)) or set(fields).intersection(Loadings.__annotations__):
            raise ValueError("CSV headings must be unique and distinct from result headings.")
        for i, row in enumerate(rows, start=2):
            try:
                if None in row or any(value is None for value in row.values()):
                    raise ValueError("The number of CSV values must match the header.")
                if not row["state_id"] or row["branch"] not in {"adsorption", "desorption"}:
                    raise ValueError("Include a state_id and use branch adsorption or desorption.")
                result = loadings(**{key: float(row[key]) for key in STATE_INPUTS})
                results.append({**row, **asdict(result)})
            except (TypeError, ValueError) as exc:
                raise ValueError(f"{states.name}, row {i}: {exc}") from exc
    if not results:
        raise ValueError("The state CSV contains no observations.")
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[*fields, *Loadings.__annotations__])
        writer.writeheader()
        writer.writerows(results)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--states", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args(argv)
    try:
        run(options.states, options.out)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
