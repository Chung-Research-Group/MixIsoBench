"""Generalized statistical model of Ruthven and Wong for two gases in a zeolite.

Ruthven and Wong, Ind. Eng. Chem. Fundam. 24, 27 (1985), DOI 10.1021/i100017a005, eqs 1 and 3 to 7.

The adsorbent is a set of equal, independent subsystems (a cage, or a part of a cage). One subsystem holds at
most m molecules. With a = K f the activity of a gas (K is the Henry constant in molecules per subsystem per
bar) the grand partition function of one subsystem is (eqs 1 and 4, with R_1 = 1)

    Xi = 1 + sum over s = 1..m of (K f)**s R_s / s!

and the loading in molecules per subsystem is c = d ln Xi / d ln a (eq 3), which gives eq 5:

    c = sum_s (K f)**s R_s / (s - 1)!  /  [1 + sum_s (K f)**s R_s / s!]

For two gases the paper takes the geometric mean of the pure coefficients of the same occupancy s = i + j (eq 6):

    Z_ij a_A**i a_B**j = (K_A f_A)**i (K_B f_B)**j / (i! j!) * (R_A,s**i R_B,s**j)**(1 / s)

    Xi = sum over i + j <= m of Z_ij a_A**i a_B**j,      c_A = d ln Xi / d ln a_A      (eqs 3 and 7)

Notes on the printed equations:

- Printed eq 7 has no factor i in the numerator and no K_B P_B term in the denominator. Eq 3 with eq 6 gives
  both. Rota et al., Ind. Eng. Chem. Res. 27, 848 (1988), DOI 10.1021/ie00077a022, eq 2, print the m = 2 form
  with both terms. With the values of Table I the form used here gives the crossing of the two curves of
  Figure 4 of Ruthven and Wong (409 K, 100 Torr) at Y_A = 0.77 and 1.34 molecules per cage.
- Printed eq 5 and the tables of the paper give the name R_1 to the coefficient of the two-molecule term.
  This module numbers the coefficients by the occupancy: R_s belongs to s molecules (eq 4) and R_1 = 1.

With R_A,s = R_B,s = m! / ((m - s)! m**s) the model is the extended Langmuir equation with one capacity. For
m = 2 the model is the "ideal statistical model" of Rota et al. (their eqs 2 to 4 with delta_ij = 0).

The loadings come from one grand partition function. The model is thermodynamically consistent.
"""
import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares
from scipy.special import gammaln, logsumexp

IDS = {"Ruthven_generalized"}
# Conventions that the paper does not fix for a calculation from pure-component isotherms only.
# 1. Largest occupancy m of a subsystem. The paper takes a subsystem that gives 3 or 4 terms and at most about
#    four molecules. Its Table I has three terms (K and two coefficients), which is m = 3.
MAX_OCCUPANCY = 3
LARGEST_OCCUPANCY = 6
# 2. Subsystem density (mol of subsystems per kg). The paper uses loadings in molecules per cage, from the
#    structure of the zeolite. Here the density is one parameter that both gases share, fitted to the two pure
#    isotherms, if the caller does not supply it. The saturation loading m * density is between 1.0001 and
#    LARGEST_CAPACITY times the largest measured loading.
LARGEST_CAPACITY = 100.
DENSITY_GRID = 33
# 3. Pure-component fit. The paper first takes K from the Henry's law region and then fits the coefficients R_s. This module
#    fits ln K and ln R_s of both gases, and the density, in one least-squares calculation. The loading
#    residuals of each gas are divided by the norm of its loadings (the rule of the joint fits of the package).
#    With a supplied density this is a fit of each gas to absolute loading residuals.
LOG_BOUND = 100.


def _occupancy(log_x, log_coefficients):
    """Mean occupancy of one subsystem and its derivative with respect to the ln(coefficients) (eq 3)."""
    order = np.arange(1, len(log_coefficients) + 1)
    terms = np.concatenate([np.zeros((len(log_x), 1)), log_coefficients[None, :] + order[None, :] * log_x[:, None]],
                           axis=1)
    weight = np.exp(terms - logsumexp(terms, axis=1, keepdims=True))[:, 1:]
    mean = weight @ order
    return mean, weight * (order[None, :] - mean[:, None])


def _positive(value, label):
    try:
        number = math.nan if isinstance(value, (bool, np.bool_, str)) else float(value)
    except (TypeError, ValueError, OverflowError):
        number = math.nan
    if not math.isfinite(number) or number <= 0:
        raise ValueError(f"{label} must be a positive, finite number.")
    return number


@dataclass(frozen=True)
class RuthvenWong:
    """Two gases in subsystems of the given density (mol/kg).

    log_henry: ln K of each gas, K in molecules per subsystem per bar.
    log_interaction: rows of ln R_s for s = 1..m of each gas. The first column is zero (R_1 = 1). A value of
    -infinity is R_s = 0: this gas cannot have s molecules in one subsystem.
    windows: smallest and largest positive fugacity (bar) of the pure-component data of each gas.
    """

    density: float
    log_henry: np.ndarray
    log_interaction: np.ndarray
    windows: np.ndarray

    def __post_init__(self):
        log_henry = np.asarray(self.log_henry, dtype=float)
        log_r = np.asarray(self.log_interaction, dtype=float)
        windows = np.asarray(self.windows, dtype=float)
        if not math.isfinite(self.density) or self.density <= 0:
            raise ValueError("The subsystem density must be positive and finite (mol/kg).")
        if log_henry.shape != (2,) or not np.isfinite(log_henry).all():
            raise ValueError("Two finite values of ln K are required.")
        if (log_r.ndim != 2 or log_r.shape[0] != 2 or log_r.shape[1] < 1 or np.isnan(log_r).any()
                or np.any(log_r == np.inf) or np.any(log_r[:, 0] != 0.)):
            raise ValueError("ln R requires one row for each gas, with R_1 = 1 and no value of +infinity.")
        if windows.shape != (2, 2) or np.isnan(windows).any():
            raise ValueError("Each gas requires the range of its pure-component fugacities.")
        m = log_r.shape[1]
        counts = np.array([(i, s - i) for s in range(m + 1) for i in range(s + 1)])
        total = counts.sum(axis=1)
        column = np.maximum(total, 1) - 1
        # ln of (R_A,s**i R_B,s**j)**(1/s) of eq 6. A gas that is absent from a state does not contribute,
        # also if its R_s is zero.
        with np.errstate(invalid="ignore"):
            product = np.where(counts == 0, 0., counts * log_r[:, column].T)
        static = counts @ log_henry - gammaln(counts + 1).sum(axis=1) + product.sum(axis=1) / np.maximum(total, 1)
        object.__setattr__(self, "log_henry", log_henry)
        object.__setattr__(self, "log_interaction", log_r)
        object.__setattr__(self, "windows", windows)
        object.__setattr__(self, "_counts", counts)
        object.__setattr__(self, "_static", static)

    @classmethod
    def from_parameters(cls, density, henry, interaction, windows=((0., np.inf), (0., np.inf))):
        """Build the model from K (per bar) and from R_2..R_m of each gas (rows; R = 0 is permitted)."""
        henry = np.asarray(henry, dtype=float)
        interaction = np.asarray(interaction, dtype=float)
        if henry.shape != (2,) or not np.isfinite(henry).all() or np.any(henry <= 0):
            raise ValueError("Two positive, finite Henry constants are required.")
        if (interaction.ndim != 2 or interaction.shape[0] != 2 or not np.isfinite(interaction).all()
                or np.any(interaction < 0)):
            raise ValueError("R_2..R_m must be finite and nonnegative, one row for each gas.")
        with np.errstate(divide="ignore"):
            log_r = np.column_stack([np.zeros(2), np.log(interaction)])
        return cls(float(density), np.log(henry), log_r, np.asarray(windows, dtype=float))

    @property
    def max_occupancy(self):
        return self.log_interaction.shape[1]

    @property
    def henry(self):
        """K of each gas in molecules per subsystem per bar."""
        return np.exp(self.log_henry)

    @property
    def interaction(self):
        """R_s of each gas for s = 1..m (eq 4)."""
        return np.exp(self.log_interaction)

    def log_partition(self, fugacities):
        """ln Xi of one subsystem (eqs 1 and 6) at two nonnegative fugacities in bar."""
        return float(logsumexp(self._log_weights(np.asarray(fugacities, dtype=float))[0]))

    def _log_weights(self, f):
        present = f > 0
        keep = (self._counts[:, ~present] == 0).all(axis=1)
        counts = self._counts[keep]
        return self._static[keep] + counts[:, present] @ np.log(f[present]), counts

    def pure_loading(self, component, fugacity):
        """Loading (mol/kg) of one gas alone (eq 5)."""
        f = np.atleast_1d(np.asarray(fugacity, dtype=float))
        if component not in (0, 1) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Specify gas 0 or 1 and finite, nonnegative fugacities in bar.")
        order = np.arange(1, self.max_occupancy + 1)
        log_coefficients = order * self.log_henry[component] - gammaln(order + 1) + self.log_interaction[component]
        loading = np.zeros_like(f)
        loading[f > 0] = self.density * _occupancy(np.log(f[f > 0]), log_coefficients)[0]
        return loading

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        log_weight, counts = self._log_weights(f)
        loading = self.density * (np.exp(log_weight - logsumexp(log_weight)) @ counts)
        if not np.isfinite(loading).all():
            raise ValueError("The loading of the statistical model is not finite at this state.")
        outside = np.any((f > 0) & ((f < self.windows[:, 0]) | (f > self.windows[:, 1])))
        return float(loading[0]), float(loading[1]), bool(outside)


def _pure_data(pure, needed):
    data = []
    for fugacity, loading in pure:
        f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
        if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
                or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
            raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
        keep = f > 0
        f, q = f[keep], q[keep]
        if len(np.unique(f)) < needed or q.size == 0 or q.max() <= 0:
            raise ValueError(f"{_count_word(needed)} distinct positive fugacities and positive adsorption "
                             "are required for each gas.")
        data.append((f, q))
    return data


def _count_word(number):
    return {4: "Four", 5: "Five", 6: "Six", 7: "Seven"}.get(number, str(number))


def _langmuir_start(x, q, capacity, m):
    """ln(coefficients) of (1 + b x)**m: the Langmuir isotherm of the given capacity."""
    order = np.arange(1, m + 1)
    below = q < capacity
    affinity = np.median(q[below] / ((capacity - q[below]) * x[below])) if below.any() else 1.
    affinity = min(max(affinity, 1e-30), 1e30)
    return np.array([math.log(math.comb(m, int(s))) for s in order]) + order * math.log(affinity)


def _fit_gas(log_x, q, density, starts):
    """Fit ln(coefficients) of one gas at a fixed density to absolute loading residuals."""
    def residual(v):
        return density * _occupancy(log_x, v)[0] - q

    def jacobian(v):
        return density * _occupancy(log_x, v)[1]

    best = None
    for start in starts:
        trial = least_squares(residual, np.clip(start, -LOG_BOUND + 1., LOG_BOUND - 1.), jac=jacobian,
                              bounds=(-LOG_BOUND, LOG_BOUND), x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13,
                              max_nfev=400)
        if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
    if best is None:
        raise ValueError("The statistical model did not fit the pure-component isotherm.")
    return best


def fit_pure_pair(pure, max_occupancy=MAX_OCCUPANCY, density=None):
    """Fit the density (if not supplied) and ln K, ln R_s of both gases. Return a RuthvenWong model."""
    whole = isinstance(max_occupancy, (int, np.integer)) and not isinstance(max_occupancy, (bool, np.bool_))
    if not whole or not 1 <= int(max_occupancy) <= LARGEST_OCCUPANCY:
        raise ValueError(f"max_occupancy must be an integer from 1 to {LARGEST_OCCUPANCY}.")
    m = int(max_occupancy)
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    data = _pure_data(pure, max(4, m + 1))
    f_scale = [f.max() for f, _ in data]
    log_x = [np.log(f / scale) for (f, _), scale in zip(data, f_scale)]
    norm = [np.linalg.norm(q) for _, q in data]
    largest = max(q.max() for _, q in data)

    def gases_at(value, previous):
        fits = []
        for g, (f, q) in enumerate(data):
            starts = [_langmuir_start(f / f_scale[g], q, m * value, m)]
            if previous is not None:
                starts.append(previous[g])
            fits.append(_fit_gas(log_x[g], q, value, starts))
        return fits

    if density is not None:
        density = _positive(density, "subsystem_density_mol_kg")
        if m * density <= largest:
            raise ValueError("A measured loading is above the saturation loading m * density of the model.")
        fits = gases_at(density, None)
        coefficients = [fit.x for fit in fits]
    else:
        lower, upper = math.log(1.0001 * largest / m), math.log(LARGEST_CAPACITY * largest / m)
        # The cost has several minima along the density. Scan the density, then refine each minimum of the scan.
        grid = np.linspace(lower, upper, DENSITY_GRID)
        cost, kept, previous = [], [], None
        for value in grid:
            fits = gases_at(math.exp(value), previous)
            previous = [fit.x for fit in fits]
            kept.append(previous)
            cost.append(sum(2. * fit.cost / n ** 2 for fit, n in zip(fits, norm)))
        cost = np.asarray(cost)

        def residual(v):
            parts = [(math.exp(v[0]) * _occupancy(log_x[g], v[1 + g * m:1 + (g + 1) * m])[0] - data[g][1]) / norm[g]
                     for g in range(2)]
            return np.concatenate(parts)

        def jacobian(v):
            scale = math.exp(v[0])
            rows = []
            for g in range(2):
                mean, slope = _occupancy(log_x[g], v[1 + g * m:1 + (g + 1) * m])
                block = np.zeros((len(mean), 1 + 2 * m))
                block[:, 0] = scale * mean / norm[g]
                block[:, 1 + g * m:1 + (g + 1) * m] = scale * slope / norm[g]
                rows.append(block)
            return np.vstack(rows)

        low = np.r_[lower, np.full(2 * m, -LOG_BOUND)]
        high = np.r_[upper, np.full(2 * m, LOG_BOUND)]
        best = None
        for k in range(DENSITY_GRID):
            if (k > 0 and cost[k - 1] < cost[k]) or (k < DENSITY_GRID - 1 and cost[k + 1] <= cost[k]):
                continue
            start = np.clip(np.r_[grid[k], kept[k][0], kept[k][1]], low + 1e-9, high - 1e-9)
            trial = least_squares(residual, start, jac=jacobian, bounds=(low, high), x_scale="jac",
                                  ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=1000)
            if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
                best = trial
        if best is None:
            raise ValueError("The statistical model did not fit the pure-component isotherms.")
        if best.x[0] > upper - 1e-3:
            raise ValueError("The pure-component isotherms are too close to lines: they do not identify the subsystem density.")
        density = math.exp(best.x[0])
        coefficients = [best.x[1:1 + m], best.x[1 + m:]]

    order = np.arange(1, m + 1)
    log_henry, log_r = [], []
    for v, scale in zip(coefficients, f_scale):
        # Coefficient of x**s is (K f_scale)**s R_s / s! with x = f / f_scale (eq 4).
        log_henry.append(v[0] - math.log(scale))
        log_r.append(np.r_[0., (v - order * v[0] + gammaln(order + 1))[1:]])
    windows = np.asarray([(f.min(), f.max()) for f, _ in data])
    return RuthvenWong(density, np.asarray(log_henry), np.asarray(log_r), windows)


def train(workflow, pure, calibration=None, *, model_inputs=None):
    """Fit both pure-component isotherms at one temperature and return the mixture model.

    model_inputs is optional. It may give "max_occupancy" (an integer, default 3) and
    "subsystem_density_mol_kg" (for a zeolite: mol of cages per kg, as in the paper). Binary data are not used.
    """
    if workflow not in IDS:
        raise ValueError(f"Unknown statistical-model workflow {workflow!r}.")
    try:
        inputs = dict(model_inputs or {})
    except (TypeError, ValueError):
        inputs = {"": None}
    if set(inputs) - {"max_occupancy", "subsystem_density_mol_kg"}:
        raise ValueError("model_inputs may contain only max_occupancy and subsystem_density_mol_kg.")
    return fit_pure_pair(pure, inputs.get("max_occupancy", MAX_OCCUPANCY), inputs.get("subsystem_density_mol_kg"))
