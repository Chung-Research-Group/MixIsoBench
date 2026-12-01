"""Nitta's heterogeneous group/site model and Ruthven's original cage isotherm.

Both numerical workflows take structural information separately from the unary
isotherms. The only quantities regressed here are the two positive unary
affinities at the supplied temperature. See docs/models/zeolite-models.md.
"""

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import gammaln, logsumexp, xlogy

from .vacancy import _training_data


IDS = frozenset({"Nitta_heterogeneous", "Ruthven_cage"})


def _positive(value, label):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{label} must be a positive finite scalar")
    try:
        value = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{label} must be a positive finite scalar") from exc
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{label} must be a positive finite scalar")
    return value


def _fraction_logs(values):
    with np.errstate(divide="ignore"):
        return np.log(values)


def _solve_balance(equations, start):
    result = least_squares(equations, start, ftol=1e-12, gtol=1e-12, xtol=1e-12,
                           max_nfev=400)
    if not result.success or np.max(np.abs(result.fun)) > 2e-8:
        raise ValueError("Nitta site and group mass balances did not converge")
    return result.x


class NittaSurface:
    """Eqs. 14, 17 and 29 of Nitta et al., doi:10.1252/jcej.17.45."""

    def __init__(self, site_capacity_mol_kg, site_fractions, occupancies,
                 energy_offsets_K, temperature_K):
        self.scale = _positive(site_capacity_mol_kg, "site_capacity_mol_kg")
        temp = _positive(temperature_K, "temperature_K")
        fractions = np.asarray(site_fractions, float)
        if (fractions.ndim != 1 or not len(fractions) or not np.isfinite(fractions).all()
                or np.any(fractions <= 0) or not np.isclose(fractions.sum(), 1, rtol=0, atol=1e-9)):
            raise ValueError("site_fractions must be positive and sum to one")
        n = np.array(occupancies, dtype=float, copy=True)
        if (n.ndim != 2 or n.shape[0] != 2 or n.shape[1] < 1 or not np.isfinite(n).all()
                or np.any(n < 0) or np.any(n.sum(axis=1) <= 0) or np.any(n.sum(axis=0) <= 0)):
            raise ValueError("occupancies must give the sites used per group for each of two gases")
        offsets = np.asarray(energy_offsets_K, float)
        if (offsets.shape != (len(fractions), n.shape[1]) or not np.isfinite(offsets).all()
                or np.any(offsets[0] != 0)):
            raise ValueError("energy_offsets_K requires one row per site type, with reference row zero")
        self.n = n
        self.log_n = _fraction_logs(n)
        self.log_ratio = offsets / temp
        self.log_fractions = np.log(fractions)
        self.saturation = self.scale / n.sum(axis=1)

    def _available(self, log_vacant):
        # From Eqs. 12/13/15 the reciprocal of Y_g is a weighted vacancy sum.
        return logsumexp(self.log_fractions[:, None] + self.log_ratio + log_vacant[:, None], axis=0)

    def _balance(self, vacant, available, group_coverage):
        log_odds = logsumexp(self.log_ratio + group_coverage - available, axis=1)
        return vacant + np.logaddexp(0., log_odds)

    def inverse_pure(self, component, loading):
        # Known unary loading fixes the total coverage of each functional group.
        if not 0 < loading < self.saturation[component]:
            raise ValueError("Nitta unary loading must be strictly between zero and saturation")
        density = loading / self.scale
        group = self.log_n[component] + np.log(density)
        log_vacancy = np.log1p(-loading / self.saturation[component])
        anchor = np.argmax(self.log_fractions)

        def residual(v):
            equations = self._balance(v, self._available(v), group)
            # The sum over site types gives the exact total vacancy. Using it
            # for one balance retains sensitivity near complete occupation.
            equations[anchor] = logsumexp(self.log_fractions + v) - log_vacancy
            return equations

        vacant = _solve_balance(residual, np.full(len(self.log_fractions), log_vacancy))
        return np.log(density) - self.n[component] @ self._available(vacant)

    def loadings(self, log_activity):
        if np.all(np.isneginf(log_activity)):
            return np.zeros(2)

        def residual(vacant):
            available = self._available(vacant)
            density = log_activity + self.n @ available
            group = logsumexp(density[:, None] + self.log_n, axis=0)
            return self._balance(vacant, available, group)

        start = np.zeros(len(self.log_fractions))
        vacant = _solve_balance(residual, start)
        number_per_site = np.exp(log_activity + self.n @ self._available(vacant))
        return self.scale * number_per_site


class RuthvenCage:
    """Independent cages with the original free-volume weight for two or more molecules."""

    def __init__(self, cage_density_mol_kg, molecular_volume_fractions):
        self.scale = _positive(cage_density_mol_kg, "cage_density_mol_kg")
        b = np.asarray(molecular_volume_fractions, float)
        if b.shape != (2,) or not np.isfinite(b).all() or np.any(b <= 0) or np.any(b >= 1):
            raise ValueError("molecular_volume_fractions must be two effective molecule/cage ratios in (0, 1)")
        # Reject impractically large enumerations instead of truncating the partition sum.
        if min(b) < 1/250000 or np.prod(1 + 1/b) > 250000:
            raise ValueError("cage parameters exceed the supported count grid of 250000 state pairs")
        nmax = np.floor(1 / b).astype(int)
        counts = np.indices(tuple(nmax + 1)).reshape(2, -1).T
        n = counts.sum(axis=1)
        free = 1 - counts @ b
        # Integer multiples of a supplied ratio can round to just below one;
        # a nominally full cage has zero weight even at large activity.
        keep = (n <= 1) | (free > 4*np.finfo(float).eps)
        self.counts = counts[keep]
        n, free = n[keep], free[keep]
        # A(0,0) = A(1,0) = A(0,1) = 1. The measured Henry constants already
        # include single-molecule confinement (Ruthven textbook Eq. 3.102).
        self.log_weight = xlogy(n, np.where(n < 2, 1., free)) - gammaln(1 + self.counts).sum(axis=1)
        self.saturation = self.scale * np.max(self.counts, axis=0)
        self.unary = []
        for species in range(2):
            mask = self.counts[:, 1-species] == 0
            self.unary.append((self.counts[mask, species], self.log_weight[mask]))

    def inverse_pure(self, component, loading):
        if not 0 < loading < self.saturation[component]:
            raise ValueError("Ruthven unary loading must be strictly between zero and saturation")
        count, weight = self.unary[component]
        target = loading/self.scale

        def residual(log_a):
            terms = weight + count*log_a
            return float(count @ np.exp(terms-logsumexp(terms)) - target)

        return brentq(residual, -745., 745., xtol=1e-11)

    def loadings(self, log_activity):
        active = np.isfinite(log_activity)
        keep = (self.counts[:, ~active] == 0).all(axis=1)
        count = self.counts[keep]
        weights = self.log_weight[keep] + count[:, active] @ log_activity[active]
        return self.scale * (np.exp(weights - logsumexp(weights)) @ count)


def train(workflow, pure, *, model_inputs):
    """Fit one affinity per gas, minimizing squared log-fugacity residuals."""
    if workflow not in IDS:
        raise ValueError(f"Unknown zeolite model {workflow!r}")
    cls = NittaSurface if workflow == "Nitta_heterogeneous" else RuthvenCage
    try:
        if not isinstance(model_inputs, dict):
            raise ValueError(f"{workflow} requires a model-inputs parameter dictionary")
        geometry = cls(**model_inputs)
    except TypeError as exc:
        raise ValueError(f"Invalid {workflow} model inputs: {exc}") from exc
    if len(pure) != 2:
        raise ValueError("Expected unary data for two components")
    log_k, windows = [], []
    for gas, data in enumerate(pure):
        f, q = _training_data(data, 2)
        if np.any(q <= 0) or np.any(q >= geometry.saturation[gas]):
            raise ValueError(f"{workflow} requires positive loadings below the supplied structural "
                             f"capacity at positive fugacity for component {gas+1}")
        log_a = np.array([geometry.inverse_pure(gas, loading) for loading in q])
        log_k.append(np.mean(log_a-np.log(f)))
        windows.append((min(f), max(f)))
    log_k, windows = np.array(log_k), np.array(windows)

    def predict(partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite nonnegative component fugacities in bar")
        q = geometry.loadings(log_k + _fraction_logs(f))
        if not np.isfinite(q).all():
            raise ValueError(f"{workflow} returned a nonfinite loading")
        outside = np.any((f > 0) & ((f < windows[:, 0]) | (f > windows[:, 1])))
        return float(q[0]), float(q[1]), bool(outside)

    return predict
