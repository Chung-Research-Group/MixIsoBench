"""Mixed-gas generalized BET of Hamid and Chen, DOI 10.1021/acs.iecr.4c00666.

Equations 30–33 use partial *pressures* and a separately determined dew
point at the gas composition. Loadings are absolute, in mol/kg.
"""
from collections.abc import Mapping

import numpy as np

from ..thermodynamic_langmuir._generalized_langmuir import ChenGL


class GBETDomainError(ValueError):
    """A single-vapour gBET prediction is unavailable at the requested state."""


def monolayer_model(parameters):
    """Validate the supplied constant-temperature parameters before solving."""
    fields = {"capacity_phi_mol_kg": (), "affinity_bar_inv": (2,), "tau_phi": (2,),
              "tau12": (), "area_ratios": (2,)}
    if not isinstance(parameters, Mapping):
        raise ValueError("Supply the gBET monolayer parameters as a mapping.")
    values = {}
    for name, shape in fields.items():
        value = np.asarray(parameters.get(name))
        if value.shape != shape or value.dtype.kind not in "ifu" or not np.isfinite(value).all():
            raise ValueError(f"gBET parameter {name} must contain finite numeric values of shape {shape}.")
        values[name] = float(value) if not shape else value
    return ChenGL(capacity_phi=values["capacity_phi_mol_kg"], area_ratios=values["area_ratios"],
                  K=values["affinity_bar_inv"], tau_phi=values["tau_phi"], tau12=values["tau12"])


def predict(parameters, partial_pressures_bar, dew_pressure_bar, liquid_mole_fractions, eta):
    """Return component loadings for one binary vapour state.

    Supply the intrinsic monolayer parameters at the state temperature,
    the physical dew pressure and incipient liquid composition for its T,y,
    and the applicable dimensionless pressure correction eta. Missing VLE
    cannot be replaced with a fictitious saturation pressure. For a pure
    endpoint, supply its pure saturation pressure and its unary eta.
    """
    p = np.asarray(partial_pressures_bar, dtype=float)
    if p.shape != (2,) or not np.isfinite(p).all() or np.any(p < 0):
        raise ValueError("Provide two finite, nonnegative partial pressures in bar.")
    if not np.any(p):
        return np.zeros(2)
    if dew_pressure_bar is None or liquid_mole_fractions is None or eta is None:
        raise GBETDomainError("A physical dew point, its liquid composition, and eta are required.")
    dew = np.asarray(dew_pressure_bar)
    eta = np.asarray(eta)
    if any(value.shape or value.dtype.kind not in "ifu" for value in (dew, eta)):
        raise GBETDomainError("The physical dew pressure and eta must be scalar numbers.")
    dew, eta = float(dew), float(eta)
    if not np.isfinite([dew, eta]).all() or min(dew, eta) <= 0:
        raise GBETDomainError("The physical dew pressure and eta must both be finite and positive.")
    liquid = np.asarray(liquid_mole_fractions)
    if (liquid.shape != (2,) or liquid.dtype.kind not in "ifu" or not np.isfinite(liquid).all() or
            np.any(liquid < 0) or np.any(liquid > 1) or
            abs(liquid.sum() - 1) > 1e-9 or np.any(liquid[p == 0] != 0)):
        raise GBETDomainError("Provide the normalized dew liquid composition in the same gas order.")
    pressure = float(p.sum())
    if pressure >= dew:
        raise GBETDomainError("Gas-only evaluation requires pressure below the physical dew point.")
    ratio = (pressure / dew) / eta
    if ratio >= 1:
        raise GBETDomainError("The multilayer series diverges at or above the effective dew pressure.")
    mono = monolayer_model(parameters)
    # Eqs. 31 and 32 divided through by (1-r) give exactly the gL
    # monolayer equations at effective arguments p_i/(1-r). The activity
    # coefficients depend on the monolayer composition including vacancies.
    solved = mono.solve(p / (1 - ratio), audit=True)
    if solved["distinct_roots"] > 1:
        raise GBETDomainError("Multiple monolayer solutions at this state; no unique loading.")
    q_mono = np.asarray(solved["q"])
    # Subtract the occupied monolayer area from Eq. 30. The condensed
    # layers occupy r/(1-r) times that area, with average area sum(x*_i A_i).
    n_condensed = (q_mono @ mono.area_ratios) * ratio / ((1 - ratio) * (liquid @ mono.area_ratios))
    total = q_mono + n_condensed * liquid
    if not np.isfinite(total).all():
        raise GBETDomainError("Nonfinite multilayer loading at this state.")
    return total
