"""Heterogeneous extended Langmuir with the adsorption energies of the gases matched site by site.

Marczewski, Deryło-Marczewska and Jaroniec, Monatsh. Chem. 120, 225 (1989), DOI 10.1007/BF00809278,
eqs 5 to 12.

The paper assumes that the energies of all gases rise together from site to site (eq 5), so that a site is the
same fraction F of the way up the integral energy distribution of each pure gas (eq 6). The integral over the
energies of all gases is then one integral over F (eq 8). With the Langmuir equation on each site (eqs 9 to 12):

    theta_i = integral from 0 to 1 of  Kbar_i p_i exp[z_i(F)] / (1 + sum_j Kbar_j p_j exp[z_j(F)])  dF

z_i(F) = E_i(F) - Ebar_i is the reduced energy of gas i at the fraction F, measured from its mean, and Kbar_i
is the Langmuir constant at the mean energy. Both come from the pure-component isotherm of gas i (eq 11 with one gas).

Convention of this module: the paper leaves the energy distribution open. Each pure gas has the UNILAN
isotherm here, a uniform distribution of half-width s_i, so that z_i(F) = s_i (2 F - 1) and Kbar_i = 1 / c_i
(see adsorbed_solution/unilan.py). The pure-component fits are independent. With equal widths the integral is the
analytic equation of the workflow AHEL_uniform; with different widths it has no closed form and is done by
Gauss-Legendre quadrature.
"""
from dataclasses import dataclass
import math

import numpy as np

from ..adsorbed_solution.unilan import Unilan, fit_unilan

IDS = frozenset({"HEL_matched_U"})
# Nodes of one Gauss-Legendre panel in u = 2 F - 1. The nearest pole of the integrand is pi / max(s) from the
# real axis and a panel is at most 2 / max(s) wide, so 20 nodes reach the rounding error.
NODES, WEIGHTS = np.polynomial.legendre.leggauss(20)


def matched_coverage(log_activity, width):
    """Eq 11 for uniform energy distributions: z_i(F) = s_i (2 F - 1).

    log_activity is ln(Kbar_i p_i) of each gas (-inf for an absent gas) and width is the half-width s_i.
    """
    log_a, s = np.asarray(log_activity, dtype=float), np.asarray(width, dtype=float)
    panels = max(1, math.ceil(s.max()))
    edges = np.linspace(-1., 1., panels + 1)
    half = .5 * (edges[1:] - edges[:-1])
    u = (.5 * (edges[1:] + edges[:-1])[:, None] + half[:, None] * NODES[None, :]).ravel()
    weight = (half[:, None] * WEIGHTS[None, :]).ravel()
    local = log_a[:, None] + s[:, None] * u[None, :]                  # ln of Kbar_i p_i exp(z_i) at each node
    occupancy = np.exp(local - np.logaddexp(0., np.logaddexp.reduce(local, axis=0)))
    return .5 * occupancy @ weight                                    # dF = du / 2


@dataclass(frozen=True)
class MatchedUnilan:
    """Rows of parameters are (m mol/kg, c bar, s) of the UNILAN isotherm of each gas."""

    parameters: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        p = np.asarray(self.parameters, dtype=float)
        if p.shape != (2, 3) or not np.isfinite(p).all() or np.any(p[:, :2] <= 0) or np.any(p[:, 2] < 0):
            raise ValueError("The matched-energy model needs m > 0, c > 0 and s >= 0 for two gases.")

    def coverage(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        _, centre, width = np.asarray(self.parameters, dtype=float).T
        with np.errstate(divide="ignore"):
            return matched_coverage(np.log(f) - np.log(centre), width)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        # Convention: each gas keeps the capacity of its own pure-component fit, q_i = m_i theta_i.
        loading = np.asarray(self.parameters, dtype=float)[:, 0] * self.coverage(f)
        outside = np.any((f > 0) & ((f < self.windows[:, 0] * (1 - 1e-10)) | (f > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit a UNILAN isotherm to each pure gas at one temperature and return the mixture model of eq 11."""
    if workflow not in IDS:
        raise ValueError(f"Unknown matched-energy workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_unilan(f, q) for f, q in pure]
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    parameters = np.asarray([(fit.capacity, fit.centre, fit.width) for fit in fits])
    return MatchedUnilan(parameters, np.asarray(windows))


def pure_isotherms(model):
    """The UNILAN isotherm of each gas of a trained model."""
    return [Unilan(*row) for row in np.asarray(model.parameters, dtype=float)]
