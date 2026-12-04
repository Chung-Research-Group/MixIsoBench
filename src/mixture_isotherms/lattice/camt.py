"""Co-adsorption mean-field theory (CAMT) for a common lattice of sites.

Kundu, Sillar and Sauer, Chem. Sci. 11, 643–655 (2020),
doi:10.1039/C9SC03008E, Eqs. 6, 8 and 24–26. Each adsorbed molecule
occupies one site. A site capacity is needed to convert uptake to coverage.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import root
from scipy.special import softmax

from .vacancy import _training_data


@dataclass(frozen=True)
class CAMT:
    site_capacity: float
    affinity_bar_inv: tuple
    lateral: tuple
    fit_ranges_bar: tuple
    anisotropy: float = 1.
    mixing: str = "geometric"

    def __post_init__(self):
        k, lateral = np.asarray(self.affinity_bar_inv), np.asarray(self.lateral)
        windows = np.asarray(self.fit_ranges_bar)
        if (not np.isfinite(self.site_capacity) or self.site_capacity <= 0
                or k.shape != (2,) or not np.isfinite(k).all() or np.any(k <= 0)
                or lateral.shape != (2,) or not np.isfinite(lateral).all()
                or not np.isfinite(self.anisotropy) or self.anisotropy < 0):
            raise ValueError("CAMT needs a positive shared site capacity and affinities, and "
                             "finite lateral parameters and a nonnegative anisotropy factor.")
        if (windows.shape != (2, 2) or not np.isfinite(windows).all()
                or np.any(windows <= 0) or np.any(windows[:, 1] < windows[:, 0])):
            raise ValueError("Each gas needs positive ordered pure-component fugacity bounds.")
        interaction = np.diag(lateral.astype(float))
        if self.mixing == "arithmetic":
            if self.anisotropy != 1.:
                raise ValueError("CMFfit-AM uses the unscaled arithmetic mean in Eq. 25.")
            cross = lateral.mean()
        elif self.mixing == "geometric":
            if np.any(lateral < 0):
                raise ValueError("The attractive CAMT geometric mean requires nonnegative lateral parameters.")
            cross = self.anisotropy * np.sqrt(lateral[0]) * np.sqrt(lateral[1])
        else:
            raise ValueError("Choose arithmetic or geometric mean for CAMT.")
        interaction[0, 1] = interaction[1, 0] = cross
        # Positive spectral part bounds the destabilizing quadratic interaction.
        # For a common three-state lattice, the largest variance along any unit
        # direction is at most one quarter the squared diameter of its 3 values.
        # This rejects parameter sets that could admit multiple phases.
        vals, vecs = np.linalg.eigh(interaction)
        positive = (vecs * np.maximum(0., vals)) @ vecs.T
        separation = positive[0, 0] + positive[1, 1] - 2 * positive[0, 1]
        diameter2 = max(positive[0, 0], positive[1, 1], separation)
        if diameter2 >= 4. - 1e-12:
            raise ValueError("CAMT interaction parameters fall outside the verified single-phase regime.")
        interaction.setflags(write=False)
        object.__setattr__(self, "_interaction", interaction)

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("CAMT requires two finite nonnegative partial pressures in bar.")
        if not np.any(f):
            return 0., 0., False
        log_activity = np.full(2, -np.inf)
        present = f > 0
        log_activity[present] = np.log(f[present]) + np.log(np.asarray(self.affinity_bar_inv)[present])

        def coverage(shift):
            return softmax(np.append(log_activity + shift, 0.))[:2]

        def residual(shift):
            return shift - self._interaction @ coverage(shift)

        def jacobian(shift):
            theta = coverage(shift)
            return np.eye(2) - self._interaction @ (np.diag(theta) - np.outer(theta, theta))

        result = root(residual, np.zeros(2), jac=jacobian, tol=1e-11)
        if not np.all(np.abs(residual(result.x)) < 1e-9):
            raise ValueError("The CAMT equilibrium composition solver did not converge.")
        q = self.site_capacity * coverage(result.x)
        extra = any(fi > 0 and not lo <= fi <= hi
                    for fi, (lo, hi) in zip(f, self.fit_ranges_bar))
        return float(q[0]), float(q[1]), extra


def train(pure, *, site_capacity, anisotropy=1., mixing="geometric"):
    """Fit each unary Eq. 24 at one T (f in bar, q and site_capacity in mol/kg).

    Capacity is the number of moles of shared, singly occupied sites per
    kilogram. It must be supplied independently of this linear regression.
    For corrected GM, supply the structural factor from Eq. 29 independently.
    """
    if site_capacity is None or not np.isfinite(site_capacity) or site_capacity <= 0:
        raise ValueError("Supply the shared site capacity in mol/kg for CAMT.")
    if len(pure) != 2:
        raise ValueError("CAMT requires two pure-component isotherms.")
    k, lateral, windows = [], [], []
    for dataset in pure:
        f, q = _training_data(dataset, 2)
        theta = q/site_capacity
        if np.any(theta <= 0) or np.any(theta >= 1.) or len(np.unique(theta)) < 2:
            raise ValueError("Finite pure observations must give at least two distinct coverages in (0,1).")
        rhs = np.log(theta) - np.log1p(-theta) - np.log(f)
        design = np.column_stack((np.ones_like(theta), theta))
        intercept, slope = np.linalg.lstsq(design, rhs, rcond=None)[0]
        if mixing == "geometric" and slope < -1e-12:
            raise ValueError("Pure-component fit implies repulsion; the attractive CAMT geometric mean is inapplicable.")
        k.append(float(np.exp(intercept)))
        lateral.append(max(0., float(slope)) if mixing == "geometric" else float(slope))
        windows.append((f[0], f[-1]))
    return CAMT(float(site_capacity), tuple(k), tuple(lateral), tuple(windows), float(anisotropy), mixing)
