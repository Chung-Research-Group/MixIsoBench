"""Hill-de Boer mixture on 1000 Gaussian patches, with the patches of the two gases matched by rank (Nakahara).

T. Nakahara, Chem. Eng. Sci. 41, 2093 (1986), DOI 10.1016/0009-2509(86)87126-3.

Pure gas (the model isotherm of Ross and Olivier), eqs 1 to 5. A patch k has the Hill-de Boer isotherm of a
two-dimensional van der Waals fluid,

    P = K_k theta_k / (1 - theta_k) exp[theta_k / (1 - theta_k) - 2 alpha theta_k / (k T beta)]       (2)

with theta_k = beta / sigma_k. The adsorption potentials U_k of the patches divide 0 to 5 kcal/mol into 50
divisions of 0.1 kcal/mol, with the mean potential 2.5 kcal/mol, and

    K_k = Kbar exp[-(U_k - 2.5) / (R T0)],  T0 = 77.5 K                       (1), (3)
    f_k = sqrt(gamma / pi) exp[-gamma (U_k - 2.5)**2]                        (4)
    theta = sum_k theta_k f_k                                               (5)
    q = q_s theta                                                           (9)

Kbar (pressure) is the average Henry's constant of eq 1, gamma the heterogeneity parameter ((kcal/mol)**-2) and
q_s the amount adsorbed at theta = 1. The paper fixes c = 2 alpha / (k T beta) from the constants of the gas.

Mixture, eqs 6 to 9. The paper makes 1000 patches from the counts of eq 4 and pairs patch i of gas 1 with patch
i of gas 2 in the order of the potential: the strongest patch of one gas is the strongest of the other. On each
pair the Hoory-Prausnitz equation of the two-dimensional van der Waals mixture holds for j = 1, 2:

    ln[K_j beta_j x_j / ((sigma - beta_m) P y_j)] + beta_j / (sigma - beta_m)
        - (2 / (sigma k T)) [alpha_j x_j + sqrt(alpha_1 alpha_2) (1 - x_j)] = 0                     (6)
    beta_m = beta_1 x_1 + beta_2 x_2,   theta_j = beta_j x_j / sigma                                 (6), (7)
    theta_j(mixture) = (1/1000) sum_i theta_j,i,   q_j = q_s,j theta_j(mixture)                      (7), (9)

The paper prints beta_m = beta_2 x_1 + beta_2 x_2, a misprint for the linear rule above: with x_j = 1 eq 6
becomes eq 2 only with beta_m = beta_j. With c_j = 2 alpha_j / (k T beta_j) and the area ratio
rho = beta_1 / beta_2, eq 6 for gas 1 reads

    ln(P y_1 / K_1) = ln theta_1 - ln(1 - theta) + (theta_1 + rho theta_2) / (1 - theta)
                      - c_1 theta_1 - sqrt(c_1 c_2 rho) theta_2,    theta = theta_1 + theta_2,

and for gas 2 the same with 1 and 2 exchanged and 1 / rho in place of rho. Each pair of patches is a two-
dimensional van der Waals mixture, so the derivatives d ln p_i / d n_j are symmetric on a patch.

The counts of eq 4: n_k = 1000 x 0.1 f_k, rounded up when the fraction is above (1 - phi). phi is the number that
the paper calls "the fraction" (0.496, 0.570 and 0.500 for gamma = 1.5, 2.0 and 3.0). This reading gives exactly
1000 patches for the three values, 26 and 32 divisions with patches for gamma = 3.0 and 2.0, and the pairs of
Figure 4 (`paper_patch_counts`, `matched_patches`).

Conventions of this module that the paper does not fix:

* The paper reads gamma, Kbar and q_s from a graphical superposition on model isotherms, with c from the gas
  constants alpha and beta (Table 1). Here the pure-component fit has four numbers for each gas, q_s, Kbar, gamma and c,
  fitted to absolute loading residuals at one temperature. c is kept below 0.98 of the critical value 27/4 of
  eq 2, so that each patch isotherm has one branch.
* The mixture needs beta_1 / beta_2. The paper takes alpha and beta from the gas. Here beta_1 / beta_2 is
  q_s,2 / q_s,1: the two gases cover one surface area. Then the loadings are reciprocal.
* The weights of the patches are the values of eq 4 at the 50 midpoints, normalized to one, and the pairs are
  made from the cumulative weights. This is the limit of the 1000 patches without the rounding of the counts.
  The same weights serve the pure-component fit and the mixture.
* Fugacity in bar replaces pressure; K is in bar and the loadings are in mol/kg.
* The mixture on each pair of patches is the low-density branch of eq 6: Newton's method follows it from the
  dilute state, with both fugacities multiplied by one factor. A state where a patch loses local stability on
  the way (a two-dimensional phase change) gives no result. There is no equal-area construction.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import least_squares

IDS = {"Nakahara_HdB"}
# Constants of the paper: R in kcal/(mol K) as in the text, T0 in K, the potentials in kcal/mol.
GAS_CONSTANT = 1.987e-3
REFERENCE_TEMPERATURE = 77.5
DIVISION = .1
POTENTIALS = DIVISION * (np.arange(50) + .5)
MEAN_POTENTIAL = 2.5
# ln K_k - ln Kbar of each division (eqs 1 and 3). The strongest patch has the smallest K.
OFFSETS = -(POTENTIALS - MEAN_POTENTIAL) / (GAS_CONSTANT * REFERENCE_TEMPERATURE)
CRITICAL = 27. / 4.
SUBCRITICAL = .98
# A fit with q_s at this multiple of the largest measured loading does not identify q_s.
LARGEST_CAPACITY = 100.
SMALLEST_GAMMA, LARGEST_GAMMA = .02, 1000.
# Largest correction of ln[theta_j / (1 - theta)] in one step of the path from the dilute state.
STRIDE = .5
UNSTABLE = ("A patch is not locally stable at this state: a two-dimensional phase change. "
            "The van der Waals mixture gives no single-phase loading.")


def patch_weights(gamma):
    """Weights of the 50 divisions from eq 4, normalized to one, and their derivatives with respect to ln gamma."""
    if not math.isfinite(gamma) or gamma <= 0:
        raise ValueError("The heterogeneity parameter gamma must be positive and finite.")
    square = (POTENTIALS - MEAN_POTENTIAL) ** 2
    log_w = -gamma * square
    w = np.exp(log_w - log_w.max())
    w /= w.sum()
    return w, gamma * w * (w @ square - square)


def paper_patch_counts(gamma, fraction=.5):
    """Integer counts of the 1000 patches (eq 4 times 1000 x 0.1), rounded up above the fraction 1 - phi."""
    f = 1000. * DIVISION * math.sqrt(gamma / math.pi) * np.exp(-gamma * (POTENTIALS - MEAN_POTENTIAL) ** 2)
    whole = np.floor(f)
    return (whole + (f - whole > 1. - fraction)).astype(int)


def matched_patches(weight_1, weight_2):
    """Pairs of divisions (k_1, k_2) and their weights when the two gases fill the same patches in rank order.

    The rank order of eq 6 pairs the i-th strongest patch of gas 1 with the i-th strongest patch of gas 2. For
    weights in place of counts the pairs are the overlaps of the cumulative distributions.
    """
    w1, w2 = np.asarray(weight_1, dtype=float), np.asarray(weight_2, dtype=float)
    c1, c2 = np.cumsum(w1[::-1]), np.cumsum(w2[::-1])           # strongest patch (largest U) first
    total = min(c1[-1], c2[-1])
    edges = np.unique(np.concatenate(([0.], c1, c2)))
    edges = edges[edges <= total * (1 + 1e-12)]
    width = np.diff(edges)
    keep = width > 1e-14 * total
    middle = .5 * (edges[:-1] + edges[1:])[keep]
    rank_1 = np.minimum(np.searchsorted(c1, middle), len(w1) - 1)
    rank_2 = np.minimum(np.searchsorted(c2, middle), len(w2) - 1)
    return len(w1) - 1 - rank_1, len(w2) - 1 - rank_2, width[keep]


def hill_de_boer(log_ratio, attraction):
    """Coverage of eq 2 at ln(P / K) for c = 2 alpha / (k T beta) < 27/4, with d theta / d ln(P/K) and d theta / dc.

    In z = ln[theta / (1 - theta)] eq 2 reads z + exp(z) - c expit(z) = ln(P / K), which increases with z.
    """
    target = np.asarray(log_ratio, dtype=float)
    c = float(attraction)
    if not 0. <= c < CRITICAL:
        raise ValueError("The attraction 2 alpha / (k T beta) must be at least zero and below 27/4.")
    with np.errstate(over="ignore"):
        low = np.where(target <= 1., target - 1., np.log(np.maximum(target, 1.) / 2.))
    high = target + c + 1.
    z = np.where(target < 0., target, np.log1p(np.maximum(target, 0.)))
    for _ in range(200):
        theta = 1. / (1. + np.exp(-z))
        value = z + np.exp(np.minimum(z, 700.)) - c * theta - target
        low = np.where(value < 0., z, low)
        high = np.where(value > 0., z, high)
        slope = 1. + np.exp(np.minimum(z, 700.)) - c * theta * (1. - theta)
        step = z - value / slope
        bisect = (step <= low) | (step >= high)
        new = np.where(bisect, .5 * (low + high), step)
        if np.all(np.abs(new - z) <= 1e-13 * (1. + np.abs(z))):
            z = new
            break
        z = new
    theta = 1. / (1. + np.exp(-z))
    slope = 1. + np.exp(np.minimum(z, 700.)) - c * theta * (1. - theta)
    curve = theta * (1. - theta) / slope
    return theta, curve, curve * theta


def _log_fugacity_derivatives(theta, attraction, area_ratio):
    """G_ij = d ln p_i / d theta_j of eq 6 on each patch; rows of theta are patches."""
    c1, c2 = attraction
    rho = area_ratio
    t1, t2 = theta[:, 0], theta[:, 1]
    vacant = 1. - t1 - t2
    g = np.empty(theta.shape + (2,))
    g[:, 0, 0] = 1. / t1 + 1. / vacant + (vacant + t1 + rho * t2) / vacant ** 2 - c1
    g[:, 0, 1] = 1. / vacant + (rho * vacant + t1 + rho * t2) / vacant ** 2 - math.sqrt(c1 * c2 * rho)
    g[:, 1, 0] = 1. / vacant + (vacant / rho + t1 / rho + t2) / vacant ** 2 - math.sqrt(c1 * c2 / rho)
    g[:, 1, 1] = 1. / t2 + 1. / vacant + (vacant + t1 / rho + t2) / vacant ** 2 - c2
    return g


def patch_residual(z, log_ratio, attraction, area_ratio):
    """Eq 6 in the form ln p_j(model) - ln(p_j / K_j), with z_j = ln[theta_j / (1 - theta)], and the coverages."""
    c1, c2 = attraction
    rho = area_ratio
    e = np.exp(z)
    theta = e / (1. + e.sum(axis=1))[:, None]
    r1 = z[:, 0] + e[:, 0] + rho * e[:, 1] - c1 * theta[:, 0] - math.sqrt(c1 * c2 * rho) * theta[:, 1]
    r2 = z[:, 1] + e[:, 0] / rho + e[:, 1] - c2 * theta[:, 1] - math.sqrt(c1 * c2 / rho) * theta[:, 0]
    return np.column_stack((r1, r2)) - log_ratio, theta


def _stable(theta, attraction, area_ratio):
    g = _log_fugacity_derivatives(theta, attraction, area_ratio)
    return (g[:, 0, 0] > 0) & (g[:, 0, 0] * g[:, 1, 1] - g[:, 0, 1] * g[:, 1, 0] > 0)


def _newton(z, log_ratio, attraction, area_ratio, iterations=100):
    """Damped Newton iteration on eq 6 for all patches at once. Returns z or None."""
    for _ in range(iterations):
        residual, theta = patch_residual(z, log_ratio, attraction, area_ratio)
        size = np.abs(residual).max()
        if size < 1e-12:
            return z
        g = _log_fugacity_derivatives(theta, attraction, area_ratio)
        dtheta = theta[:, :, None] * (np.eye(2)[None] - theta[:, None, :])       # d theta_j / d z_l
        jac = np.einsum("pij,pjl->pil", g, dtheta)
        det = jac[:, 0, 0] * jac[:, 1, 1] - jac[:, 0, 1] * jac[:, 1, 0]
        if np.any(~np.isfinite(det)) or np.any(np.abs(det) < 1e-300):
            return None
        step = -np.column_stack((jac[:, 1, 1] * residual[:, 0] - jac[:, 0, 1] * residual[:, 1],
                                 jac[:, 0, 0] * residual[:, 1] - jac[:, 1, 0] * residual[:, 0])) / det[:, None]
        step *= np.minimum(1., 2. / np.maximum(np.abs(step).max(axis=1), 1e-300))[:, None]
        factor = np.ones(len(z))
        for _ in range(40):
            trial = z + factor[:, None] * step
            new = np.abs(patch_residual(trial, log_ratio, attraction, area_ratio)[0]).max(axis=1)
            worse = ~(new <= np.maximum(np.abs(residual).max(axis=1) * (1. - 1e-4 * factor), 1e-12))
            if not worse.any():
                break
            factor = np.where(worse, .5 * factor, factor)
        z = trial
    residual, _ = patch_residual(z, log_ratio, attraction, area_ratio)
    return z if np.abs(residual).max() < 1e-9 else None


def patch_coverages(log_ratio, attraction, area_ratio):
    """theta_j on each pair of patches from eq 6. log_ratio[:, j] is ln(p_j / K_j); rows are patches.

    The solution is the low-density branch: it is followed from the dilute state at the same gas composition.
    """
    target = np.asarray(log_ratio, dtype=float)
    z = _follow(target, attraction, area_ratio)
    _, theta = patch_residual(z, target, attraction, area_ratio)
    return theta


def _follow(target, attraction, area_ratio):
    """Follow each pair of patches from the dilute state: both fugacities times exp(s), s up to zero."""
    position = min(0., -2. - target.max())
    z = target + position                                   # dilute limit: z_j = ln(p_j / K_j)
    z = _newton(z, target + position, attraction, area_ratio)
    if z is None:
        raise ValueError(UNSTABLE)
    step = .25
    while position < 0.:
        size = min(step, -position)
        trial = _newton(z + size, target + position + size, attraction, area_ratio, iterations=30)
        # A large correction of the dilute-like prediction z + size is a jump to another branch.
        if trial is None or np.abs(trial - z - size).max() > STRIDE:
            step *= .5
            if step < 1e-8:
                raise ValueError(UNSTABLE)
            continue
        _, theta = patch_residual(trial, target + position + size, attraction, area_ratio)
        if not _stable(theta, attraction, area_ratio).all():
            raise ValueError(UNSTABLE)
        z, position, step = trial, position + size, min(2. * step, 1.)
    return z


@dataclass(frozen=True)
class GaussianHillDeBoer:
    """Pure-component isotherm of eqs 1 to 5 and 9: capacity q_s (mol/kg), Kbar (bar), gamma ((kcal/mol)**-2) and c."""

    capacity: float
    kbar: float
    gamma: float
    attraction: float

    def __post_init__(self):
        values = (self.capacity, self.kbar, self.gamma, self.attraction)
        if (not all(math.isfinite(v) for v in values) or self.capacity <= 0 or self.kbar <= 0 or self.gamma <= 0
                or not 0. <= self.attraction < CRITICAL):
            raise ValueError("The Gaussian Hill-de Boer isotherm needs q_s > 0, Kbar > 0, gamma > 0 and "
                             "0 <= c < 27/4.")

    def log_affinity(self):
        """ln K_k of the 50 divisions (K in bar)."""
        return math.log(self.kbar) + OFFSETS

    def loading(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Fugacity must be finite and nonnegative (bar).")
        flat = np.atleast_1d(f)
        q = np.zeros(flat.shape)
        positive = flat > 0
        if positive.any():
            weight, _ = patch_weights(self.gamma)
            theta = hill_de_boer(np.log(flat[positive])[:, None] - self.log_affinity()[None, :],
                                 self.attraction)[0]
            q[positive] = self.capacity * (theta @ weight)
        return float(q[0]) if f.ndim == 0 else q.reshape(f.shape)


def fit_pure(fugacity, loading):
    """Fit q_s, Kbar, gamma and c of one gas to absolute loading residuals at one temperature."""
    f, q = np.asarray(fugacity, dtype=float), np.asarray(loading, dtype=float)
    if (f.ndim != 1 or f.shape != q.shape or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0)):
        raise ValueError("Supply paired nonnegative, finite data with zero loading at zero fugacity.")
    keep = f > 0
    f, q = f[keep], q[keep]
    if len(np.unique(f)) < 4 or q.max() <= 0:
        raise ValueError("Four distinct positive fugacities and positive adsorption are required.")
    f_scale, q_scale = f.max(), q.max()
    log_x, target = np.log(f / f_scale), q / q_scale
    limit = SUBCRITICAL * CRITICAL
    log_henry = math.log(max((target / np.exp(log_x)).max(), 1e-12))
    memory = {}

    def model(v):
        key = tuple(v)
        if memory.get("key") != key:
            log_capacity, log_k, log_gamma, c = v
            weight, d_weight = patch_weights(math.exp(log_gamma))
            theta, curve, curve_c = hill_de_boer(log_x[:, None] - log_k - OFFSETS[None, :], c)
            scale = math.exp(log_capacity)
            value = scale * (theta @ weight)
            jac = np.column_stack((value, -scale * (curve @ weight), scale * (theta @ d_weight),
                                   scale * (curve_c @ weight)))
            memory.update(key=key, value=value - target, jac=jac)
        return memory

    lower = np.array([math.log(1.0001), log_henry - 80., math.log(SMALLEST_GAMMA), 0.])
    upper = np.array([math.log(LARGEST_CAPACITY), log_henry + 80., math.log(LARGEST_GAMMA), limit])
    best = None
    for capacity in (1.2, 3.):
        for gamma in (.5, 3., 30.):
            for c in (.1 * limit, .5 * limit):
                weight, _ = patch_weights(gamma)
                # Henry coefficient of the model: q_s sum_k w_k / K_k.
                log_k = math.log(capacity) - log_henry + math.log(weight @ np.exp(-OFFSETS))
                start = np.clip([math.log(capacity), log_k, math.log(gamma), c], lower, upper)
                result = least_squares(lambda v: model(v)["value"], start, jac=lambda v: model(v)["jac"],
                                       bounds=(lower, upper), x_scale="jac", ftol=1e-13, xtol=1e-13, gtol=1e-13,
                                       max_nfev=500)
                if np.isfinite(result.cost) and (best is None or result.cost < best.cost):
                    best = result
    if best is None:
        raise ValueError("The Gaussian Hill-de Boer isotherm did not fit the pure-component isotherm.")
    log_capacity, log_k, log_gamma, c = best.x
    if log_capacity > math.log(LARGEST_CAPACITY) - 1e-3:
        raise ValueError("The pure-component isotherm is too close to a line: it does not identify the capacity q_s.")
    return GaussianHillDeBoer(float(math.exp(log_capacity) * q_scale), float(math.exp(log_k) * f_scale),
                              float(math.exp(log_gamma)), float(c))


@dataclass(frozen=True)
class RankMatchedHillDeBoer:
    """Binary mixture of eqs 6 to 9 on the patches of two Gaussian Hill-de Boer gases matched by rank.

    area_ratio is beta_1 / beta_2; None takes q_s,2 / q_s,1 (one surface area). windows holds the fugacity range
    (bar) of each pure-component isotherm.
    """

    gases: tuple
    windows: np.ndarray
    area_ratio: float = None

    def __post_init__(self):
        if self.area_ratio is not None and not (math.isfinite(self.area_ratio) and self.area_ratio > 0):
            raise ValueError("The area ratio beta_1 / beta_2 must be positive and finite.")

    def ratio(self):
        if self.area_ratio is not None:
            return float(self.area_ratio)
        return self.gases[1].capacity / self.gases[0].capacity

    def patches(self):
        """Division of each gas and weight of each pair of patches."""
        return matched_patches(patch_weights(self.gases[0].gamma)[0], patch_weights(self.gases[1].gamma)[0])

    def coverage(self, partial_f_bar):
        """theta_j of eq 7 and the coverages of each pair of patches."""
        f = np.asarray(partial_f_bar, dtype=float)
        k1, k2, weight = self.patches()
        log_k = np.column_stack((self.gases[0].log_affinity()[k1], self.gases[1].log_affinity()[k2]))
        theta = patch_coverages(np.log(f)[None, :] - log_k, [g.attraction for g in self.gases], self.ratio())
        return weight @ theta, theta

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Provide two finite, nonnegative fugacities in bar.")
        loading = np.zeros(2)
        present = f > 0
        if present.all():
            loading = np.array([g.capacity for g in self.gases]) * self.coverage(f)[0]
        elif present.any():
            i = int(np.argmax(present))
            loading[i] = self.gases[i].loading(f[i])
        if not np.isfinite(loading).all():
            raise ValueError("The Hill-de Boer patch model returned a nonfinite loading.")
        outside = np.any(present & ((f < self.windows[:, 0] * (1 - 1e-10)) | (f > self.windows[:, 1] * (1 + 1e-10))))
        return float(loading[0]), float(loading[1]), bool(outside)


def train(workflow, pure, calibration=None):
    """Fit both gases at one temperature and return the mixture of eqs 6 to 9. Binary data are not used."""
    if workflow not in IDS:
        raise ValueError(f"Unknown Hill-de Boer patch workflow {workflow!r}.")
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    gases = tuple(fit_pure(f, q) for f, q in pure)
    windows = []
    for f, _ in pure:
        f = np.asarray(f, dtype=float)
        windows.append((f[f > 0].min(), f.max()))
    return RankMatchedHillDeBoer(gases, np.asarray(windows))
