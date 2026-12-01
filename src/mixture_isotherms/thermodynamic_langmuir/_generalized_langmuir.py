"""Published Hamid et al. (2022) generalized Langmuir equations.

DOI 10.1002/aic.17663, Eqs. 16, 23-26 and 29-31.  Equation 29 is
implemented as the sum of fractions, with j-specific denominators.  It is
NOT replaced by a derivative of Eq. 28.  Published thermodynamic claims are
not assumed: unequal-area ideal limits and the multicomponent activity
expression require separate reciprocity checks.

Component order is adsorbate 1, adsorbate 2, phantom vacancy.  q in the
paper denotes relative molecular area; this code calls it area_ratios so
that q(f) can retain the benchmark's uptake API.  Fugacity is bar and
uptake/capacity_phi are mol/kg.  No gas EOS correction is introduced.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.optimize import root, brentq


DOI = "10.1002/aic.17663"


def activity_log(x, area_ratios, tau, alpha=0.3):
    """Eq. 29 exactly; accepts (..., n) compositions, complex steps too."""
    x = np.asarray(x)
    a = np.asarray(area_ratios)
    tau = np.asarray(tau)
    G = np.exp(-alpha * tau)
    w = x * a
    denominator = w @ G
    return ((w * w / (denominator * denominator)) @
            (tau * (G - 1)).T) * a


def composition_from_logratios(u):
    u = np.asarray(u)
    logs = np.concatenate([u, np.zeros(u.shape[:-1] + (1,), dtype=u.dtype)], axis=-1)
    logs = logs - np.max(logs.real, axis=-1, keepdims=True)
    e = np.exp(logs)
    return e / e.sum(axis=-1, keepdims=True)


def pure_uptake(P, capacity_phi, K, tau_phi, area_ratio, return_info=False):
    """One gas plus vacancy, same Eq. 16/29 as the mixture solver.

    A vector Newton solution is followed by a bracket fallback for failed
    entries.  Fallback roots are enumerated; multiple roots are reported.
    """
    P = np.asarray(P, dtype=float)
    shape = P.shape
    pp = P.ravel()
    if np.any(pp < 0) or not np.isfinite(pp).all():
        raise ValueError("Fugacity must be finite and nonnegative")
    positive = pp > 0
    out = np.zeros(len(pp))
    info = {"max_residual": 0., "fallback_count": 0, "multiple_root_count": 0,
            "minimum_logf_slope": float("inf")}
    if positive.any():
        a = np.array([area_ratio, 1.])
        tau = np.array([[0., tau_phi], [-tau_phi, 0.]])
        logkf = np.log(K * pp[positive])

        def correction(u):
            x = composition_from_logratios(np.asarray(u)[..., None])
            gamma = activity_log(x, a, tau)
            return gamma[..., 0] - gamma[..., 1]

        u = logkf - area_ratio * tau_phi * (np.exp(-.3 * tau_phi) - 1.)
        for _ in range(50):
            residual = u + correction(u) - logkf
            if np.max(np.abs(residual)) < 3e-12:
                break
            derivative = 1 + np.imag(correction(u + 1e-25j)) / 1e-25
            derivative = np.where(np.abs(derivative) < 1e-6,
                                  np.sign(derivative + 1e-30)*1e-6, derivative)
            u -= np.clip(residual / derivative, -3., 3.)
        residual = u + correction(u) - logkf
        failed = np.flatnonzero(np.abs(residual) > 1e-8)
        for index in failed:
            grid = np.linspace(-100., 100., 801)
            values = grid + correction(grid) - logkf[index]
            crossings = np.flatnonzero(values[:-1] * values[1:] < 0)
            roots = [brentq(lambda z: float(z + correction(z) - logkf[index]),
                            grid[i], grid[i+1], xtol=1e-12) for i in crossings]
            if not roots:
                raise RuntimeError("Published gL pure root could not be bracketed")
            # Dilute-connected branch starts at the smallest occupied fraction.
            u[index] = min(roots)
            info["fallback_count"] += 1
            info["multiple_root_count"] += int(len(roots) > 1)
        x = composition_from_logratios(u[:, None])
        out[positive] = capacity_phi * x[:, 0] / (x @ a)
        info["max_residual"] = float(np.max(np.abs(u + correction(u) - logkf)))
        info["minimum_logf_slope"] = float(np.min(1 + np.imag(correction(u+1e-25j))/1e-25))
    out = out.reshape(shape)
    result = float(out) if out.ndim == 0 else out
    return (result, info) if return_info else result


@dataclass
class ChenGL:
    capacity_phi: float
    K: np.ndarray
    tau_phi: np.ndarray
    tau12: float
    area_ratios: np.ndarray
    alpha: float = 0.3

    def __post_init__(self):
        self.K = np.asarray(self.K, dtype=float)
        self.tau_phi = np.asarray(self.tau_phi, dtype=float)
        self.area_ratios = np.asarray(self.area_ratios, dtype=float)
        if self.K.shape != (2,) or self.tau_phi.shape != (2,) or self.area_ratios.shape != (2,):
            raise ValueError("This implementation requires two adsorbates")
        if (self.capacity_phi <= 0 or np.any(self.K <= 0) or
                np.any(self.area_ratios <= 0) or self.alpha != .3):
            raise ValueError("Positive capacity/K/areas and published alpha=.3 required")
        if not np.isfinite([self.capacity_phi, *self.K, *self.tau_phi,
                            self.tau12, *self.area_ratios]).all():
            raise ValueError("Nonfinite gL parameter")
        self.areas = np.r_[self.area_ratios, 1.]
        self.tau = np.array([[0., self.tau12, self.tau_phi[0]],
                             [-self.tau12, 0., self.tau_phi[1]],
                             [-self.tau_phi[0], -self.tau_phi[1], 0.]])
        self.metadata = {
            "name": "Chen gL (published Eqs. 16, 23-26, 29-31; binary calibrated)",
            "reference_doi": DOI,
            "analytical_reciprocal": False,
            "analytical_reciprocal_note": "Published family has unequal-area ideal-limit counterexample; numerical evaluation is separate.",
            "activity_expression": "Hamid2022 Eq29, not gradient of Eq28",
            "activity_denominator_convention": "sum_j of j-specific fractions",
            "binary_calibrated": True,
            "temperature_transfer": False,
            "branch_policy": "dilute-connected continuation if direct multistart finds multiple roots",
        }

    def ln_gamma(self, x):
        return activity_log(x, self.areas, self.tau, self.alpha)

    def _residual(self, u, logkf):
        x = composition_from_logratios(u)
        g = self.ln_gamma(x)
        return u + g[:2] - g[2] - logkf

    def _residual_jac(self, u, logkf):
        return np.column_stack([np.imag(self._residual(
            np.asarray(u, dtype=complex) + np.eye(2)[j]*1e-25j, logkf))/1e-25
                                for j in range(2)])

    def _one_root(self, logkf, initial):
        result = root(self._residual, initial, args=(logkf,),
                      jac=self._residual_jac, method="hybr", options={"xtol": 1e-10, "maxfev": 200})
        residual = float(np.max(np.abs(self._residual(result.x, logkf))))
        if not np.isfinite(result.x).all() or residual > 2e-8:
            return None
        return result.x

    def _continue(self, f):
        low = min(1., 1e-7/max(float(np.max(f*self.K)), 1e-300))
        factors = np.geomspace(max(low, 1e-16), 1., 24)
        infinite = self.ln_gamma(np.array([0., 0., 1.]))[:2]
        u = np.log(self.K*f*factors[0]) - infinite
        previous = factors[0]
        for fac in factors:
            trial = self._one_root(np.log(self.K*f*fac), u + np.log(fac/previous))
            if trial is None:
                raise RuntimeError("Published gL continuation failed")
            u = trial
            previous = fac
        return u

    def solve(self, f, audit=False):
        f = np.asarray(f, dtype=float)
        if f.shape != (2,) or np.any(f < 0) or not np.isfinite(f).all():
            raise ValueError("Two finite nonnegative fugacities required")
        if np.any(f == 0):
            uptake = np.zeros(2)
            info = {"multiple_root_count": 0, "max_residual": 0.}
            for i in np.flatnonzero(f > 0):
                uptake[i], info = pure_uptake(f[i], self.capacity_phi, self.K[i],
                    self.tau_phi[i], self.area_ratios[i], return_info=True)
            return {"q": uptake, "residual": info["max_residual"],
                    "distinct_roots": 1+info["multiple_root_count"],
                    "used_continuation": False, "converged": True}
        logkf = np.log(self.K*f)
        infinite = self.ln_gamma(np.array([0., 0., 1.]))[:2]
        seed = logkf-infinite
        starts = [seed]
        if audit:
            starts += [seed+v for v in ([4, 4], [-4, -4], [5, -5], [-5, 5],
                                       [10, 0], [0, 10], [-10, 0], [0, -10])]
        roots = []
        failed = 0
        for initial in starts:
            sol = self._one_root(logkf, initial)
            if sol is None:
                failed += 1
            elif all(np.linalg.norm(sol-other, ord=np.inf) > 1e-5 for other in roots):
                roots.append(sol)
        use_continuation = len(roots) != 1
        u = self._continue(f) if use_continuation else roots[0]
        x = composition_from_logratios(u)
        uptake = self.capacity_phi*x[:2]/np.dot(x, self.areas)
        jac_u = self._residual_jac(u, logkf)
        return {"q": uptake, "x_including_vacancy": x,
                "area_fractions": x*self.areas/np.dot(x, self.areas),
                "residual": float(np.max(np.abs(self._residual(u, logkf)))),
                "distinct_roots": len(roots), "failed_starts": failed,
                "used_continuation": use_continuation, "converged": True,
                "residual_jac_condition": float(np.linalg.cond(jac_u)),
                "logratio": u}

    def q(self, f):
        return self.solve(f)["q"]

    def jac(self, f):
        """Implicit derivative d loading_i / d ln fugacity_j (mol/kg)."""
        f = np.asarray(f, dtype=float)
        if np.any(f <= 0):
            raise ValueError("Jacobian requires strictly positive fugacity")
        solved = self.solve(f)
        u = solved["logratio"]
        def uptake(v):
            x = composition_from_logratios(v)
            return self.capacity_phi*x[:2]/(x@self.areas)
        dn_du = np.column_stack([np.imag(uptake(np.asarray(u, dtype=complex)+
                                    np.eye(2)[j]*1e-25j))/1e-25 for j in range(2)])
        return np.linalg.solve(self._residual_jac(u, np.log(self.K*f)).T, dn_du.T).T

    def henry(self):
        g = self.ln_gamma(np.array([0., 0., 1.]))
        return self.capacity_phi*self.K*np.exp(g[2]-g[:2])

    def as_parameters(self):
        return {"capacity_phi": float(self.capacity_phi), "K": self.K.tolist(),
                "tau_phi": self.tau_phi.tolist(), "tau12": float(self.tau12),
                "area_ratios": self.area_ratios.tolist(), "alpha": self.alpha}

    @classmethod
    def from_parameters(cls, p):
        return cls(**p)
