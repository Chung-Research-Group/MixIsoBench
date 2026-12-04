"""Wilkins et al. (2025), executable single-temperature binary DSBET selection.

Site assessment follows Figs. S3/S4. In a mixed one-/two-site pair, fit the
single-site gas first and constrain the sum of dual capacities to its capacity
(F-200, Tables 7 and 8). This preserves the same unary curves for all pairings.
The calibration criterion is a MixIsoBench option, not a rule in the paper.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.optimize import least_squares

from ..core._cohort_equations import bet
from ..core._cohort_fit import _solve, _unary, data_key, free
from .wilkins import select_dsbet


IDS = frozenset({"Wilkins_selected"})
KINDS = {"SSL": "L", "DSL": "DSL", "BET": "BET", "GAB": "BET", "AL": "AL", "DSBET": "DBET"}


class SelectionPending(ValueError):
    """The current evidence leaves the selection open.

    candidates maps the remaining numerically testable pairings to predictions.
    An incomplete pure-component fit assessment leaves the mapping empty.
    """

    def __init__(self, message, candidates=None):
        super().__init__(message)
        self.candidates = candidates or {}
        self.pure_models = next(iter(self.candidates.values())).pure_models if self.candidates else ()


def _terms(kind, p):
    """Rows contain capacity, first-layer affinity and upper-layer affinity."""
    if kind in {"L", "DSL"}:
        rows = np.asarray(p).reshape(-1, 2)
        return np.column_stack((rows, np.zeros(len(rows))))
    return np.asarray(p).reshape(-1, 3)


def _energy_order(terms):
    return terms[np.argsort(-(terms[:, 1] - terms[:, 2]), kind="stable")]


def _rational_seed(f, q, limit):
    """Read the four poles of a noiseless DSBET curve to initialize regression.

    Each site contributes Q/(1-l*f) - Q/(1-(l-b)*f). A generic two-site
    curve thus has a cubic numerator and quartic denominator. Noisy or
    degenerate data may yield complex poles; those seeds are discarded.
    """
    if len(np.unique(f)) < 7:
        return None
    x, y = f / f[-1], q / q.max()
    a = np.column_stack([x**n for n in (1, 2, 3)] + [-y*x**n for n in (1, 2, 3, 4)])
    coeff, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
    if rank != 7:
        return None
    denominator = np.r_[coeff[3:][::-1], 1.]
    roots = np.roots(denominator)
    if (len(roots) != 4 or np.any(np.abs(roots.imag) > 1e-8) or np.any(abs(roots) < 1e-12)):
        return None
    roots = roots.real
    slopes = np.polyval(np.polyder(denominator), roots)
    if np.any(np.abs(slopes) < 1e-12):
        return None
    poles = 1 / (roots*f[-1])
    residues = -q.max() * np.polyval(np.r_[coeff[:3][::-1], 0.], roots) / (roots*slopes)
    plus, minus = np.flatnonzero(residues > 0), np.flatnonzero(residues < 0)
    if len(plus) != 2 or len(minus) != 2 or np.any(poles[plus] <= 0) or np.any(poles[plus] >= limit):
        return None
    candidates = []
    for opposite in (minus, minus[::-1]):
        b = poles[plus]-poles[opposite]
        if np.any(b <= 0):
            continue
        mismatch = np.linalg.norm(residues[plus]+residues[opposite])
        sites = np.column_stack(((residues[plus]-residues[opposite])/2, b, poles[plus]))
        candidates.append((mismatch, sites))
    return min(candidates, key=lambda pair: pair[0])[1] if candidates else None


def _fit_pure(kind, data, limit):
    if kind == "DBET":
        f, q = map(np.asarray, data)
        seed = _rational_seed(f, q, limit)
        if seed is not None:
            norm = np.linalg.norm(q)
            def residual(p):
                return (_unary(kind, f, p) - q) / norm
            try:
                trial = _solve(residual, seed.ravel(), "qblqbl", limit)
            except ValueError:
                return _energy_order(_terms(kind, free(kind, data, limit)))
            if np.linalg.norm(residual(trial)) < 1e-8:
                return _energy_order(_terms(kind, trial))
            other = free(kind, data, limit)
            best = min((trial, other), key=lambda p: np.linalg.norm(residual(p)))
            return _energy_order(_terms(kind, best))

    if kind != "AL":
        return _energy_order(_terms(kind, free(kind, data, limit)))

    # Eq. 14, an anti-Langmuir isotherm has bS=bL (not bS=0).
    f, q = (np.asarray(x) for x in data)
    start = [q.max(), limit / 2]
    pars = _solve(lambda p: (p[0]*p[1]*f / (1 - p[1]*f) - q) / np.linalg.norm(q),
                  start, "ql", limit)
    return np.array([[pars[0], pars[1], pars[1]]])


def fit_pure_terms(model, pure):
    """Fit one pure-component isotherm; rows contain Q [mol/kg], bS and bL [1/bar].

    The input is a (fugacity_bar, loading_mol_kg) pair at one temperature.
    No site-capacity constraint from a second gas is imposed in this fit.
    """
    if model not in KINDS:
        raise ValueError(f"Unknown Wilkins pure-component model: {model!r}")
    key = data_key([pure, pure])[0]
    return _fit_pure(KINDS[model], key, (1-1e-9)/key[0][-1]).copy()


def pure_loadings(terms, f):
    """Evaluate a pure-component model returned by fit_pure_terms at fugacities in bar."""
    f = np.asarray(f, dtype=float)
    if np.any(f < 0) or not np.isfinite(f).all():
        raise ValueError("Provide finite nonnegative pure-component fugacities in bar.")
    result = np.zeros_like(f)
    for capacity, first, upper in terms:
        if np.any(upper * f >= 1):
            raise ValueError("Pure-component BET loading diverges.")
        result += capacity*first*f / ((1-upper*f)*(1+(first-upper)*f))
    return result


def _fixed_capacity_dual(kind, data, limit, total_capacity, independent):
    """Refit unary DSL/DSBET with one common total monolayer capacity."""
    f, q = map(np.asarray, data)
    bet_model = kind == "DBET"
    affinities = independent[:, 1:] if bet_model else independent[:, 1:2]
    lower = np.full(affinities.shape, np.log(1e-14))
    upper = np.full(affinities.shape, np.log(1e12))
    if bet_model:
        upper[:, 1] = np.log(limit)
        lower[:, 1] = np.log(min(1e-14, limit * 1e-10))
    bounds = (np.r_[1e-10, lower.ravel()], np.r_[1-1e-10, upper.ravel()])
    scale = np.linalg.norm(q)

    def unpack(v):
        capacities = total_capacity * np.array([v[0], 1-v[0]])
        return np.column_stack((capacities, np.exp(v[1:]).reshape(affinities.shape))).ravel()

    def residual(v):
        return (_unary(kind, f, unpack(v)) - q) / scale

    midpoint = np.log(np.maximum(affinities.ravel(), np.exp(lower.ravel())))
    best = None
    for fraction in (independent[0, 0] / independent[:, 0].sum(), .2, .5, .8):
        start = np.clip(np.r_[fraction, midpoint], bounds[0]+1e-11, bounds[1]-1e-11)
        fit = least_squares(residual, start, bounds=bounds, max_nfev=900,
                            ftol=1e-12, xtol=1e-12, gtol=1e-12)
        if fit.success and (best is None or fit.cost < best.cost):
            best = fit
        if best is not None and best.cost < 1e-22:
            break
    if best is None:
        raise ValueError("Wilkins fixed-total-capacity pure-component fit did not converge.")
    return _energy_order(_terms(kind, unpack(best.x)))


@lru_cache(maxsize=64)
def _fitted(kinds, key):
    # Bound the fugacity at which each multilayer term diverges just outside its own measured interval.
    limits = [(1-1e-9)/f[-1] for f, q in key]
    terms = [_fit_pure(kind, data, limit) for kind, data, limit in zip(kinds, key, limits)]
    counts = [len(term) for term in terms]
    if sorted(counts) == [1, 2]:
        dual = counts.index(2)
        terms[dual] = _fixed_capacity_dual(kinds[dual], key[dual], limits[dual],
                                          terms[1-dual][0, 0], terms[dual])
    return tuple(terms)


def _paired(terms, pairing):
    if len(terms[0]) == len(terms[1]):
        second = terms[1][::-1] if pairing == "PN" else terms[1]
        return np.stack((terms[0], second), axis=1)

    single, dual = (0, 1) if len(terms[0]) == 1 else (1, 0)
    sites = np.zeros((2, 2, 3))
    sites[:, dual] = terms[dual]
    if pairing == "EES":
        sites[:, single, 0] = terms[dual][:, 0]
        sites[:, single, 1:] = terms[single][0, 1:]
    else:
        # Table 7: single-site gas competes on ONE dual site with its full
        # fitted capacity. All of its constants on the other site are zero.
        sites[int(pairing == "PN"), single] = terms[single][0]
    return sites


@dataclass(frozen=True)
class Prediction:
    pure_models: tuple
    pairing: str
    selection_basis: str
    sites: np.ndarray
    windows: np.ndarray

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite nonnegative component fugacities in bar.")
        q = np.zeros(2)
        for site in self.sites:
            capacity, affinity, upper = site.T
            q += bet(f, capacity, affinity, upper)
        if not np.isfinite(q).all() or np.any(q < 0):
            raise ValueError("Wilkins DSBET gives a nonfinite or negative loading at this state.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(q[0]), float(q[1]), bool(outside)


def _select_calibrated(candidates, calibration):
    if len(calibration) != 2:
        raise ValueError("Calibration requires partial fugacities and two reference loadings.")
    f, ref = (np.asarray(a, dtype=float) for a in calibration)
    if (f.shape != ref.shape or f.ndim != 2 or f.shape[1] != 2 or len(f) == 0
            or not np.isfinite(f).all() or not np.isfinite(ref).all()
            or np.any(f <= 0) or np.any(ref < 0)):
        raise ValueError("Supply positive binary fugacities and both nonnegative calibration uptakes.")
    scores = {}
    for name, model in candidates.items():
        try:
            estimates = np.array([model(state)[:2] for state in f])
        except (ValueError, ArithmeticError):
            continue
        scores[name] = float(np.mean(np.abs(estimates-ref)))
    if not scores:
        raise SelectionPending("No eligible Wilkins pairing covers every calibration state.")
    lowest = min(scores.values())
    tied = [name for name, value in scores.items() if np.isclose(value, lowest, rtol=1e-10, atol=1e-12)]
    if len(tied) > 1:
        raise SelectionPending("Numerically tied calibration MAEs for Wilkins pairings: " + ", ".join(tied),
                               {name: candidates[name] for name in tied})
    return candidates[tied[0]]


def train(workflow, pure, calibration=None, *, model_inputs=None):
    """Fit at one temperature and resolve one pairing independently of test data."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Wilkins workflow: {workflow!r}")
    if not isinstance(model_inputs, dict) or not model_inputs:
        raise SelectionPending("Provide the two Wilkins pure-component isotherm assessments.")
    decision = select_dsbet(**model_inputs)
    if decision["stage"] in {"pure_fit", "exhausted", "outside_dsbet"}:
        raise SelectionPending(decision["next_action"])
    models = tuple(c["selected_model"] for c in decision["components"])
    candidates = decision["remaining_pairings"]
    if decision["stage"] == "no_pairing":
        pairing, basis = "single-site", "pure_fits"
    elif decision["accepted_pairing"]:
        pairing, basis = decision["accepted_pairing"], "accepted_" + decision["evidence"]
    elif calibration is not None:
        pairing, basis = None, "binary_calibration"
    else:
        pairing = decision["first_pairing"] or (candidates[0] if len(candidates) == 1 else None)
        basis = "trial_" + decision["evidence"] if pairing else "unresolved"

    key = data_key(pure)
    terms = _fitted(tuple(KINDS[m] for m in models), key)
    windows = np.array([(f[0], f[-1]) for f, q in key])

    def candidate(name):
        return Prediction(models, name, basis, _paired(terms, name), windows)

    if pairing is not None:
        return candidate(pairing)
    alternatives = {name: candidate(name) for name in candidates}
    if calibration is None:
        raise SelectionPending("Choose a Wilkins pairing or supply independent binary calibration: "
                               + ", ".join(candidates), alternatives)
    return _select_calibrated(alternatives, calibration)
