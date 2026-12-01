"""Binary OFAST for discrete framework phases at a specified temperature.

Coudert et al. (2009), doi:10.1021/ja904123f, Eq. 1. Within each phase,
IAST gives both component loadings and the integral of total loading over
d ln(P) at constant gas composition for an ideal gas. Work per mole of host
unit cells throughout. Relative volumes and empty-host Helmholtz energies
must use the same reference phase and crystallographic cell content.
"""
from dataclasses import dataclass, field
import math

from scipy.constants import Avogadro, R

from ..core._solution import IASTModel, PureIsotherm


@dataclass(frozen=True)
class LangmuirPhase:
    """Two unary Langmuir branches at the calculation temperature.

    capacities are molecules/cell and Henry slopes are molecules/(cell bar).
    Two zeros for a component represent complete exclusion from the phase.
    """

    name: str
    relative_empty_F_kJ_mol_cell: float
    relative_volume_A3_cell: float
    capacities: tuple
    henry_slopes: tuple
    _pure: tuple = field(init=False, repr=False, compare=False)
    _mixture: object = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        if not self.name or not all(math.isfinite(x) for x in
                                    (self.relative_empty_F_kJ_mol_cell, self.relative_volume_A3_cell)):
            raise ValueError("Supply a phase name, finite relative empty-host energy and volume.")
        if len(self.capacities) != 2 or len(self.henry_slopes) != 2:
            raise ValueError("Supply two saturation capacities and two Henry slopes in gas order.")
        pure = []
        for capacity, slope in zip(self.capacities, self.henry_slopes):
            if capacity == 0 and slope == 0:
                pure.append(None)
            elif math.isfinite(capacity) and math.isfinite(slope) and capacity > 0 and slope > 0:
                pure.append(PureIsotherm("L", (capacity, slope / capacity)))
            else:
                raise ValueError("Each capacity and Henry slope must be positive, or both zero for exclusion.")
        object.__setattr__(self, "_pure", tuple(pure))
        object.__setattr__(self, "_mixture", IASTModel(pure) if all(pure) else None)

    def _loadings_and_spreading_pressure(self, fugacities):
        if self._mixture is not None:
            state = self._mixture.state(fugacities)
            return tuple(map(float, state["n"])), state["psi"]
        q = tuple(pure.loading(f) if pure else 0.0 for pure, f in zip(self._pure, fugacities))
        psi = sum(pure.spreading_pressure(f) for pure, f in zip(self._pure, fugacities) if pure)
        return q, psi


@dataclass(frozen=True)
class PhaseState:
    name: str
    loadings_per_cell: tuple
    osmotic_kJ_mol_cell: float


def equilibrium(phases, temperature_K, pressure_bar, y1, *, coexistence_tol_kJ_mol_cell=1e-9):
    """Return all phase states and the names minimizing the osmotic potential.

    At coexistence the phase fractions, and hence a unique average loading,
    cannot be determined by this calculation. The tolerance is numerical.
    """
    if not math.isfinite(temperature_K) or temperature_K <= 0:
        raise ValueError("Temperature must be finite and positive in K.")
    if not math.isfinite(pressure_bar) or pressure_bar < 0 or not 0 <= y1 <= 1:
        raise ValueError("Require a finite nonnegative total pressure in bar and 0 <= y1 <= 1.")
    if not math.isfinite(coexistence_tol_kJ_mol_cell) or coexistence_tol_kJ_mol_cell < 0:
        raise ValueError("The numerical coexistence tolerance must be finite and nonnegative.")
    phases = tuple(phases)
    if not phases or len({phase.name for phase in phases}) != len(phases):
        raise ValueError("Supply framework phases with distinct names.")
    fugacities = pressure_bar * y1, pressure_bar * (1 - y1)
    states = []
    for phase in phases:
        q, psi = phase._loadings_and_spreading_pressure(fugacities)
        # 1 bar A³/cell = 10^-28 N_A kJ/mol of cells.
        pv = pressure_bar * phase.relative_volume_A3_cell * (1e-28 * Avogadro)
        omega = phase.relative_empty_F_kJ_mol_cell + pv - R * temperature_K * psi / 1000
        states.append(PhaseState(phase.name, q, omega))
    minimum = min(s.osmotic_kJ_mol_cell for s in states)
    stable = tuple(s.name for s in states if s.osmotic_kJ_mol_cell - minimum <= coexistence_tol_kJ_mol_cell)
    return tuple(states), stable
