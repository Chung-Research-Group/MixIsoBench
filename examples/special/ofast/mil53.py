"""Coudert et al., 304 K. Reconstruct the MIL-53(Al) stability window.

Run from an installed MixIsoBench checkout: python examples/special/ofast/mil53.py
"""
from scipy.constants import Avogadro, R
from scipy.optimize import brentq, root

from mixture_isotherms.calculators.ofast import LangmuirPhase, equilibrium


def phase_pair(delta_volume):
    # CO2, CH4. SI Table 1S lists initial slopes K_H, not Langmuir b.
    return (LangmuirPhase("lp", 0., 0., (10.1, 8.0), (2.2, .5)),
            LangmuirPhase("np", 2.5, delta_volume, (2.7, 2.1), (11., .5)))


def transition_pressures(phases, y1, pressure_brackets):
    def difference(pressure):
        states, _ = equilibrium(phases, 304., pressure, y1)
        return states[1].osmotic_kJ_mol_cell - states[0].osmotic_kJ_mol_cell

    return [brentq(difference, low, high) for low, high in pressure_brackets]


def end_of_breathing_window(phases):
    """Locate the contact of the two equilibrium boundaries in the published 304 K example."""
    def residual(state):
        p, y = state
        (lp, np_), _ = equilibrium(phases, 304., p, y)
        delta_q = sum(np_.loadings_per_cell) - sum(lp.loadings_per_cell)
        delta_volume = phases[1].relative_volume_A3_cell - phases[0].relative_volume_A3_cell
        # At contact, both Delta Omega and its derivative at fixed y vanish.
        d_omega_dp = delta_volume * (Avogadro * 1e-28) - R * .304 * delta_q / p
        return np_.osmotic_kJ_mol_cell - lp.osmotic_kJ_mol_cell, d_omega_dp

    solution = root(residual, (3.5, .125), tol=1e-11)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.x


if __name__ == "__main__":
    for delta_volume in (0., -504.):
        print(f"Delta V (np minus lp) = {delta_volume:g} A³/cell")
        phases = phase_pair(delta_volume)
        pressure, fraction = end_of_breathing_window(phases)
        print(f"  Minimum CO2 fraction for breathing: {fraction:.4f} at {pressure:.3f} bar")
        for fraction in (0.3, 0.5, 1.0):
            close, reopen = transition_pressures(phases, fraction, [(.01, 2.), (3., 12.)])
            print(f"  y_CO2={fraction:g}   lp -> np {close:.3f} bar   np -> lp {reopen:.3f} bar")
