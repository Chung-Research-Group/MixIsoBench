"""Exact one-dimensional lattice model of two rod-like gases of different lengths (Davila, Riccardo, Ramirez-Pastor).

M. Davila, J. L. Riccardo and A. J. Ramirez-Pastor, Chem. Phys. Lett. 477, 402 (2009),
DOI 10.1016/j.cplett.2009.07.031. The code uses eqs 3, 7, 8, 11, 12 and 14 to 16 of the paper.

A molecule of gas i is a straight rod that covers s_i neighbouring sites of a one-dimensional lattice of M sites
(periodic, M very large). Apart from the exclusion of double occupancy, the rods do not interact. The number of
configurations is eq 3, and eqs 7 and 8 are the chemical potentials of the adsorbed rods. theta_i = s_i N_i / M is
the fraction of the sites that gas i covers. With K_i f_i = exp(-beta Phi_i) (eq 16, so that
K_i = exp[beta (mu0_i - eps_i)] and f_i = X_i P), eqs 14 and 15 are

    ln(theta_i / s_i) + (s_i - 1) ln D - s_i ln V = ln(K_i f_i)                      i = 1, 2
    V = 1 - theta_1 - theta_2,      D = 1 - (s_1 - 1) theta_1 / s_1 - (s_2 - 1) theta_2 / s_2

Solution used here (a rearrangement of eqs 14 and 15; the tests check it against the printed equations). Let
u_i = theta_i / s_i be the molecules of gas i per site and r = V / D. D = V + u_1 + u_2 is the number of objects
(rods and vacant sites) per site, so r is the fraction of the objects that are vacant sites. Eq 14 is
u_i = K_i f_i D r**s_i, and the sum of D r and the two u_i is D. Thus

    r + K_1 f_1 r**s_1 + K_2 f_2 r**s_2 = 1                       one root r in (0, 1]
    u_i = K_i f_i r**s_i / (r + s_1 K_1 f_1 r**s_1 + s_2 K_2 f_2 r**s_2)
    q_i = M_sites u_i                                              M_sites in mol of lattice sites per kg

For one gas, q = M_sites (1 - r) / [r + s (1 - r)] with r + K f r**s = 1. The Henry constant is M_sites K, the
saturation loading is M_sites / s, and the reduced spreading pressure (integral of q d ln f) is -M_sites ln r.

The mixture is IAST with these pure-component isotherms (not stated in the paper). At the r of the mixture, gas i alone has
the fugacity F_i = (1 - r) / (K_i r**s_i), the same spreading pressure -M_sites ln r, and x_i = f_i / F_i; the
first equation above is sum x_i = 1, and q_i above is x_i / sum_j (x_j / q_j(F_j)). The identity needs the same
site density M_sites for the two gases (one lattice). The tests compare with the general IAST solver. For
s_1 = s_2 = 1 the model is the extended Langmuir equation with one capacity M_sites. For s > 1 the pure-component isotherm
differs from the multisite Langmuir isotherm of Nitta (workflow multisite_Langmuir,
K f = (theta / s) / (1 - theta)**s) by the factor D**(s - 1) of eq 14.

Conventions of this module that the paper does not fix:

* The paper takes the lengths from the structure of the molecule (one site for each CH_x group: s = 1 for methane,
  k = 2 for ethane) and gives coverages, not loadings. It does not fit isotherms. This module fits the site
  density M_sites (shared by the two gases), ln K_i and the length s_i of each gas in one least-squares
  calculation, with the loading residuals of each gas divided by the norm of its loadings (the rule of the joint
  fits of the package). The lengths are real numbers from 1 to 20, as the occupancies of multisite_Langmuir:
  eq 3 with the Gamma function in place of the factorial gives eqs 7 and 8 also for a real length. Integer
  lengths (the convention of the paper) and the site density can be supplied as model inputs.
* The fitted site density is between 1.0001 and LARGEST_SITES times the largest measured loading. A fit at the
  upper bound means that the data do not identify the site density, and it is an error.
* The paper takes M to infinity. There is no channel length in the model and no edge effect.
* The partial fugacity f_i in bar replaces X_i P of eqs 11 and 12. K_i is in 1/bar. Eq 13 (the translational
  standard chemical potential) and the adsorption energy eps_i are not separated: only K_i enters the isotherms.
* The extrapolation flag is the flag of the IAST workflows: a reference fugacity F_i of a gas that is present is
  outside the range of the pure-component data of that gas.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares
from scipy.special import logsumexp

from ..core.models import fit_pure

IDS = frozenset({"IAST_kmer_1D"})
# Bounds of the fitted lengths (sites per molecule), as for the occupancies of multisite_Langmuir.
LENGTH_BOUNDS = (1., 20.)
# Upper bound of the fitted site density, divided by the largest measured loading.
LARGEST_SITES = 1.e4
# Newton iterations for the vacancy root.
MAX_NEWTON = 200


def _vacancy_root(log_activity, lengths):
    """t = -ln r with r + sum_i exp(log_activity_i) r**s_i = 1, for each row of log_activity.

    The function h(t) = ln[exp(-t) + sum_i exp(log_activity_i - s_i t)] is convex and decreasing with h(0) >= 0,
    so Newton steps from t = 0 increase t monotonically to the root.
    """
    log_activity = np.atleast_2d(log_activity)
    t = np.zeros(log_activity.shape[0])
    for _ in range(MAX_NEWTON):
        terms = np.column_stack([-t, log_activity - lengths[None, :] * t[:, None]])
        h = logsumexp(terms, axis=1)
        weights = np.exp(terms - h[:, None])
        slope = -(weights[:, 0] + weights[:, 1:] @ lengths)
        step = -h / slope
        t = t + step
        if np.all(np.abs(step) <= 1e-15 * (1. + t)):
            break
    return t


def _number(value, label):
    try:
        number = math.nan if isinstance(value, (bool, np.bool_, str)) else float(value)
    except (TypeError, ValueError, OverflowError):
        number = math.nan
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{label} must be a positive, finite number.")
    return number


@dataclass(frozen=True)
class RodIsotherm:
    """Pure-component isotherm of rods of length s on a one-dimensional lattice: eq 14 with one gas.

    site_density M (mol of sites per kg), henry K (1/bar), length s >= 1.
    """

    site_density: float
    henry: float
    length: float

    def evaluate_log(self, logf):
        """Loading, d(loading)/d(ln f) and the integral of loading d(ln f) from zero fugacity."""
        if logf == -math.inf:
            return 0., 0., 0.
        if not math.isfinite(logf):
            raise ValueError("Log fugacity must be finite or -infinity.")
        log_activity = math.log(self.henry) + logf
        t = float(_vacancy_root(np.array([[log_activity]]), np.array([self.length]))[0])
        r = math.exp(-t)
        occupied = math.exp(log_activity - self.length * t)          # 1 - r
        objects = r + self.length * occupied                         # 1 + (s - 1)(1 - r)
        m = self.site_density
        return m * occupied / objects, m * r * occupied / objects ** 3, m * t

    def loading(self, fugacity):
        f = np.atleast_1d(np.asarray(fugacity, dtype=float))
        if f.ndim != 1 or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return _pure(f, self.site_density, self.henry, self.length)

    def spreading_pressure(self, fugacity):
        if not math.isfinite(fugacity) or fugacity < 0:
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        return self.evaluate_log(math.log(fugacity))[2] if fugacity else 0.


@dataclass(frozen=True)
class KmerLattice:
    """Two rod-like gases on a one-dimensional lattice.

    site_density: mol of lattice sites per kg. henry: K_i in 1/bar (the loading at low fugacity is
    site_density * K_i * f_i). lengths: sites per molecule, at least one. windows: smallest and largest positive
    fugacity (bar) of the pure-component data of each gas.
    """

    site_density: float
    henry: np.ndarray
    lengths: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        henry = np.asarray(self.henry, dtype=float)
        lengths = np.asarray(self.lengths, dtype=float)
        windows = np.asarray(self.windows, dtype=float)
        _number(self.site_density, "The site density")
        if henry.shape != (2,) or not np.isfinite(henry).all() or np.any(henry <= 0):
            raise ValueError("Two positive, finite values of K are required.")
        if lengths.shape != (2,) or not np.isfinite(lengths).all() or np.any(lengths < 1.):
            raise ValueError("Two finite lengths of at least one site are required.")
        if windows.shape != (2, 2) or np.isnan(windows).any():
            raise ValueError("Each gas requires the range of its pure-component fugacities.")
        object.__setattr__(self, "site_density", float(self.site_density))
        object.__setattr__(self, "henry", henry)
        object.__setattr__(self, "lengths", lengths)
        object.__setattr__(self, "windows", windows)

    def pure_isotherms(self):
        return tuple(RodIsotherm(self.site_density, float(k), float(s)) for k, s in zip(self.henry, self.lengths))

    def state(self, fugacities):
        """Molecules per site u_i (eqs 14 and 15) and the reference fugacities F_i (nan for an absent gas)."""
        f = np.asarray(fugacities, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        with np.errstate(divide="ignore"):
            log_activity = np.log(self.henry) + np.log(f)
        t = _vacancy_root(log_activity, self.lengths)[0]
        power = log_activity - self.lengths * t
        with np.errstate(divide="ignore"):
            denominator = logsumexp(np.r_[-t, np.log(self.lengths) + power])
            occupied = logsumexp(power)                                 # ln(1 - r)
        u = np.exp(power - denominator)
        reference = np.where(f > 0, np.exp(occupied - np.log(self.henry) + self.lengths * t), np.nan)
        return u, reference

    def coverages(self, fugacities):
        """theta_i, the fraction of the sites that each gas covers."""
        return self.lengths * self.state(fugacities)[0]

    def pure_loading(self, component, fugacity):
        """Loading (mol/kg) of one gas alone."""
        if component not in (0, 1):
            raise ValueError("Specify gas 0 or 1.")
        return self.pure_isotherms()[component].loading(fugacity)

    def __call__(self, partial_f_bar):
        u, reference = self.state(partial_f_bar)
        loading = self.site_density * u
        if not np.isfinite(loading).all():
            raise ValueError("The loading of the lattice model is not finite at this state.")
        present = np.isfinite(reference)
        outside = np.any(present & ((reference < self.windows[:, 0] * (1 - 1e-10))
                                    | (reference > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def _pure(f, site_density, henry, length):
    """q = M (1 - r) / [r + s (1 - r)] with r + K f r**s = 1, for an array of fugacities."""
    out = np.zeros_like(f, dtype=float)
    positive = f > 0
    if positive.any():
        log_activity = math.log(henry) + np.log(f[positive])
        t = _vacancy_root(log_activity[:, None], np.array([length]))
        log_occupied = log_activity - length * t            # ln(1 - r)
        out[positive] = site_density * np.exp(log_occupied - np.logaddexp(-t, math.log(length) + log_occupied))
    return out


def _pure_data(pure):
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    data = []
    for fugacity, loading in pure:
        f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
        if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
                or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
            raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
        keep = f > 0
        f, q = f[keep], q[keep]
        if len(np.unique(f)) < 4 or q.max(initial=0.) <= 0:
            raise ValueError("Four distinct positive fugacities and positive adsorption are required for each gas.")
        data.append((f, q))
    return data


def _lengths_input(value):
    try:
        lengths = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        lengths = np.full(1, np.nan)
    if lengths.shape != (2,) or not np.isfinite(lengths).all() or np.any(lengths < 1.):
        raise ValueError("lengths must give two finite numbers of sites per molecule, each at least one.")
    return lengths


def fit_pure_pair(pure, lengths=None, site_density=None):
    """Fit the site density, K and the lengths of the two gases (the ones not supplied). Return a KmerLattice."""
    data = _pure_data(pure)
    windows = np.asarray([(f.min(), f.max()) for f, _ in data])
    norms = [np.linalg.norm(q) for _, q in data]
    largest = max(q.max() for _, q in data)
    fixed_lengths = None if lengths is None else _lengths_input(lengths)
    fixed_density = None if site_density is None else _number(site_density, "site_density_mol_kg")
    if fixed_density is not None:
        saturation = fixed_density / (np.ones(2) if fixed_lengths is None else fixed_lengths)
        if any(q.max() >= cap for (_, q), cap in zip(data, saturation)):
            raise ValueError("A measured loading is at or above the saturation loading site_density / length.")
    density_bounds = (math.log(1.0001 * largest), math.log(LARGEST_SITES * largest))
    # Langmuir fits give the starts: Henry constant M K = Q b and saturation M / s = Q.
    langmuir = [fit_pure("langmuir", f, q).parameters for f, q in data]

    def unpack(v):
        position = 0
        if fixed_density is None:
            density, position = math.exp(v[0]), 1
        else:
            density = fixed_density
        henry = np.exp(v[position:position + 2])
        position += 2
        size = fixed_lengths if fixed_lengths is not None else np.exp(v[position:position + 2])
        return density, henry, size

    def residual(v):
        density, henry, size = unpack(v)
        return np.concatenate([(_pure(f, density, henry[g], size[g]) - q) / norms[g]
                               for g, (f, q) in enumerate(data)])

    low, high = [], []
    if fixed_density is None:
        low.append(density_bounds[0])
        high.append(density_bounds[1])
    low += [-200., -200.]
    high += [200., 200.]
    if fixed_lengths is None:
        low += [math.log(LENGTH_BOUNDS[0])] * 2
        high += [math.log(LENGTH_BOUNDS[1])] * 2
    low, high = np.asarray(low), np.asarray(high)

    capacities = np.array([p[0] for p in langmuir])
    slopes = np.array([p[0] * p[1] for p in langmuir])
    if fixed_density is not None:
        density_starts = [fixed_density]
    elif fixed_lengths is not None:
        density_starts = [max(1.0002 * largest, float(np.max(capacities * fixed_lengths))) * factor
                          for factor in (1., 1.5, 3.)]
    else:
        density_starts = [max(1.0002 * largest, float(capacities.max())) * factor for factor in (1., 2., 5., 20.)]
    best = None
    for density in density_starts:
        density = min(density, 0.99 * LARGEST_SITES * largest)
        start = [] if fixed_density is not None else [math.log(density)]
        start += list(np.log(slopes / density))
        if fixed_lengths is None:
            start += list(np.log(np.clip(density / capacities, *LENGTH_BOUNDS)))
        start = np.clip(start, low + 1e-9, high - 1e-9)
        trial = least_squares(residual, start, bounds=(low, high), x_scale="jac", ftol=1e-13, xtol=1e-13,
                              gtol=1e-13, max_nfev=2000)
        if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
    if best is None:
        raise ValueError("The lattice model did not fit the pure-component isotherms.")
    if fixed_density is None and best.x[0] > density_bounds[1] - 1e-3:
        raise ValueError("The pure-component isotherms are too close to lines: they do not identify the site density.")
    density, henry, size = unpack(best.x)
    return KmerLattice(density, henry, np.array(size, dtype=float), windows)


def train(workflow, pure, calibration=None, *, model_inputs=None):
    """Fit both pure-component isotherms at one temperature and return the mixture model.

    model_inputs is optional. It may give "lengths" (two numbers of sites per molecule, for example the integers
    of the bead model of the paper) and "site_density_mol_kg". Binary data (calibration) are not used.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown one-dimensional lattice workflow {workflow!r}.")
    try:
        inputs = dict(model_inputs or {})
    except (TypeError, ValueError):
        inputs = {"": None}
    if set(inputs) - {"lengths", "site_density_mol_kg"}:
        raise ValueError("model_inputs may contain only lengths and site_density_mol_kg.")
    return fit_pure_pair(pure, inputs.get("lengths"), inputs.get("site_density_mol_kg"))
