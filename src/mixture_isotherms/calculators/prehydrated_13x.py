"""CO2 on prehydrated zeolite 13X, DOI 10.1021/acs.iecr.6c01757.

The supplied fraction is the initial adsorbed H2O loading divided by its
saturation loading (eq. 13). The result is a conditional CO2 isotherm.
Both gas partial pressures alone are insufficient for this correlation.
"""

import argparse
import math


def co2_loading(temperature_k: float, co2_partial_pressure_bar: float, water_fraction: float) -> float:
    """Return mol CO2/kg of the published 13X sample (eqs. 6, 10–12, Table 3).

    The dry and prehydrated measurements cover 323.15–363.15 K. The humid
    series use fractions of 0.162–0.415 and CO2 pressures up to 0.34 bar.
    Fraction is loading-based, not relative humidity.
    """
    if not math.isfinite(temperature_k) or not 323.15 <= temperature_k <= 363.15:
        raise ValueError("temperature_K must lie within the measured interval 323.15–363.15 K")
    if not math.isfinite(water_fraction) or not 0 <= water_fraction <= 0.415:
        raise ValueError("initial adsorbed water fraction must be between 0 and 0.415")
    if not math.isfinite(co2_partial_pressure_bar) or not 0 <= co2_partial_pressure_bar <= 0.3399:
        raise ValueError("CO2 partial pressure must lie between 0 and 0.3399 bar")
    if co2_partial_pressure_bar == 0:
        return 0.0
    reference_k = 323.15
    log_dry_fraction = math.log1p(-water_fraction)
    log_affinity = (math.log(9.561) + 1.274 * log_dry_fraction
                    + 41816.0 / 8.314462618 * (1 / temperature_k - 1 / reference_k))
    capacity = 4.279 * math.exp(1.447 * log_dry_fraction + 0.079 * (1 - temperature_k / reference_k))
    exponent = 0.714 + 0.325 * (1 - reference_k / temperature_k)
    log_ratio = exponent * (log_affinity + math.log(co2_partial_pressure_bar))
    if log_ratio >= 0:
        return capacity / (1 + math.exp(-log_ratio))
    ratio = math.exp(log_ratio)
    return capacity * ratio / (1 + ratio)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--temperature-K", dest="temperature", type=float, required=True)
    parser.add_argument("--co2-partial-pressure-bar", dest="pressure", type=float, required=True)
    parser.add_argument("--initial-water-fraction", dest="fraction", type=float, required=True)
    args = parser.parse_args()
    try:
        loading = co2_loading(args.temperature, args.pressure, args.fraction)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"co2_loading_mol_per_kg={loading:.8g}")


if __name__ == "__main__":
    main()
