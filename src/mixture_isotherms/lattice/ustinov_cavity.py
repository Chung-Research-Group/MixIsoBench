"""Ustinov, Vashchenko & Polyakov's binary zeolite-cavity model (2001).

Eq. 1 fixes each gas's unary partition coefficients at one temperature.
Eqs. 2, 12 and 16 fill the first n localization centres, summing all ways
of assigning component labels. The random and fully ordered bounds in the
paper are not alternative predictions made by this workflow.
"""

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import least_squares
from scipy.special import logsumexp

from .vacancy import _training_data


IDS = frozenset({"Ustinov_cavity"})


def _density(value):
    if isinstance(value, (bool, np.bool_)) or not np.isscalar(value):
        raise ValueError("cage_density_mol_kg must be a finite, positive scalar")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError("cage_density_mol_kg must be a finite, positive scalar")
    return value


class UstinovCavity:
    """Sequentially accessible centres, with two unary step constants per centre.

    Row i of log_step_constants contains ln(K_ik / bar^-1) in filling order.
    If q_in is the unary partition coefficient at occupancy n, K_ik=q_ik/q_i,k-1.
    """

    def __init__(self, cage_density_mol_kg, log_step_constants):
        self.scale = _density(cage_density_mol_kg)
        self.steps = np.array(log_step_constants, dtype=float, copy=True)
        if (self.steps.ndim != 2 or self.steps.shape[0] != 2 or not self.steps.shape[1]
                or not np.isfinite(self.steps).all()):
            raise ValueError("Supply two finite rows of log step constants on the same occupancy range")

    def loadings(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite nonnegative partial fugacities in bar")
        if not np.any(f):
            return np.zeros(2)
        log_f = np.full(2, -np.inf)
        np.log(f, where=f > 0, out=log_f)
        log_activity = self.steps + log_f[:, None]
        # Equation 16 is additive over centres for each assignment. Summing
        # all assignments at fixed n gives a product of sums over the first n.
        log_factor = np.logaddexp(log_activity[0], log_activity[1])
        log_weight = np.r_[0., np.cumsum(log_factor)]
        probabilities = np.exp(log_weight - logsumexp(log_weight))
        # Centre k is accessible whenever n >= k (including occupancies above k).
        prob_accessible = np.cumsum(probabilities[:0:-1])[::-1]
        site_fractions = np.exp(log_activity - log_factor)
        return self.scale * (site_fractions @ prob_accessible)


def _fit_steps(f, q, scale, n, degree):
    # Bound the largest working matrix when fitting a browser-supplied input.
    if (n + 1) * max(len(f), degree + 1) > 2_000_000:
        raise ValueError("Supplied occupancy and unary data exceed the supported fit size")
    count = np.arange(n + 1, dtype=float)
    coordinate = np.linspace(-1., 1., n)
    # ln Q_n = n * polynomial(n) is the free-energy-per-molecule fit of
    # Fig. 2 in an equivalent polynomial basis, with 1 bar as pressure unit.
    basis = np.vstack((np.zeros(degree + 1), count[1:, None] * chebvander(coordinate, degree)))
    activity = np.log(f)[:, None] * count
    target = q / scale
    if np.any(target > n):
        raise ValueError("Pure loading exceeds the supplied maximum occupancy times cage density")

    def moments(params):
        log_weight = activity + basis @ params
        weights = np.exp(log_weight - logsumexp(log_weight, axis=1, keepdims=True))
        return weights, weights @ count

    def residual(params):
        return moments(params)[1] - target

    def jacobian(params):
        weights, mean = moments(params)
        return (weights * (count[None, :] - mean[:, None])) @ basis

    # Midpoints of observed unary filling provide approximate step affinities
    # and start the fit in occupations actually sampled at the supplied f.
    order = np.argsort(target)
    guess = -np.interp(count[1:] - 0.5, target[order], np.log(f)[order])
    start, *_ = np.linalg.lstsq(basis[1:], np.cumsum(guess), rcond=None)
    fit = least_squares(residual, start, jac=jacobian, max_nfev=4000,
                        ftol=1e-12, xtol=1e-12, gtol=1e-12)
    if not fit.success or not np.isfinite(fit.x).all():
        raise ValueError("Ustinov unary cavity free-energy fit did not converge")
    if np.linalg.matrix_rank(fit.jac) < degree + 1:
        raise ValueError("Pure-component data do not resolve the requested cavity free-energy polynomial")
    return np.diff(basis @ fit.x)


def train(workflow, pure, *, model_inputs):
    """Fit the two unary curves independently at fixed T and known cage density."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Ustinov workflow {workflow!r}")
    required = {"cage_density_mol_kg", "max_occupancy", "free_energy_degree"}
    if not isinstance(model_inputs, dict) or set(model_inputs) != required:
        raise ValueError("Ustinov_cavity requires cage_density_mol_kg, max_occupancy and free_energy_degree")
    scale = _density(model_inputs["cage_density_mol_kg"])
    n, degree = model_inputs["max_occupancy"], model_inputs["free_energy_degree"]
    for value in (n, degree):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
            raise ValueError("max_occupancy and free_energy_degree must be integers")
    if not 0 <= degree < n:
        raise ValueError("Require 0 <= free_energy_degree < max_occupancy")
    if len(pure) != 2:
        raise ValueError("Ustinov_cavity requires two pure-component isotherms at the same temperature")
    steps, windows = [], []
    for series in pure:
        f, q = _training_data(series, degree + 1)
        steps.append(_fit_steps(f, q, scale, n, degree))
        windows.append((min(f), max(f)))
    model = UstinovCavity(scale, steps)
    ranges = np.asarray(windows)

    def predict(partial_f_bar):
        q1, q2 = model.loadings(partial_f_bar)
        f = np.asarray(partial_f_bar, dtype=float)
        outside = np.any((f > 0) & ((f < ranges[:, 0]) | (f > ranges[:, 1])))
        return float(q1), float(q2), bool(outside)

    return predict
