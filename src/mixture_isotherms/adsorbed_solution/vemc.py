"""Binary virial excess mixing coefficient model with fixed pure Toth fits."""

import math

import numpy as np
from scipy.optimize import brentq, root

from ..core._solution import IASTModel, PureIsotherm, _fugacity
from ..core.models import fit_pure


IDS = {"VEMC_T"}


def _basis(q):
    n1, n2 = q
    return np.array([[2*n2, 3*n1*n2, 1.5*n2*n2],
                     [2*n1, 1.5*n1*n1, 3*n1*n2]])


def _toth_inverse(curve, loading):
    capacity, affinity, exponent = curve.parameters
    log_fraction = math.log(loading/capacity)
    return log_fraction - math.log(affinity) - math.log(-math.expm1(exponent*log_fraction))/exponent


class VEMC:
    """Wang & LeVan (2010), Eqs. 13–14. Fugacity in bar, loading in mol/kg."""

    def __init__(self, pure, coefficients):
        self.pure = tuple(pure)
        self.coefficients = np.asarray(coefficients, dtype=float)
        if len(pure) != 2 or any(c.family != "T" for c in pure):
            raise ValueError("VEMC_T requires two pure-component Toth isotherms.")
        if self.coefficients.shape != (3,) or not np.isfinite(self.coefficients).all():
            raise ValueError("Supply three finite excess virial coefficients (b12, c112, c122).")
        self.ideal = IASTModel(self.pure)

    def inverse_log(self, loadings):
        """Return log partial fugacities at two positive adsorbed amounts."""
        q = np.asarray(loadings, dtype=float)
        if q.shape != (2,) or not np.isfinite(q).all() or np.any(q <= 0):
            raise ValueError("Two finite positive loadings are required for inverse VEMC.")
        occupied = q / [p.parameters[0] for p in self.pure]
        lo, hi = occupied[0], 1.0 - occupied[1]
        if occupied.sum() >= 1 or np.nextafter(lo, hi) >= hi:
            raise ValueError("Binary loading is outside the capacity domain of the fixed pure-component fits.")

        # v_i = n_i / n_i^0, with v1 + v2 = 1 at equal spreading pressure.
        # The spreading-pressure difference has opposite limiting signs.
        def pure_logs(v):
            return [_toth_inverse(p, n/w) for p, n, w in zip(self.pure, q, (v, 1-v))]

        def difference(v):
            if v <= lo or q[0]/v >= self.pure[0].parameters[0]:
                return np.inf
            if v >= hi or q[1]/(1-v) >= self.pure[1].parameters[0]:
                return -np.inf
            logs = pure_logs(v)
            return self.pure[0].evaluate_log(logs[0])[2] - self.pure[1].evaluate_log(logs[1])[2]

        v = brentq(difference, lo, hi, xtol=5e-324, rtol=1e-15)
        return np.log(q/q.sum()) + pure_logs(v) + _basis(q) @ self.coefficients

    def _hessian(self, q):
        b, c112, c122 = self.coefficients
        cross = 2*b + 3*c112*q[0] + 3*c122*q[1]
        return np.array([[3*c112*q[1], cross], [cross, 3*c122*q[0]]])

    def state(self, fugacity):
        f = _fugacity(fugacity)
        ideal = self.ideal.state(f)
        if not np.all(f) or not self.coefficients.any():
            return ideal
        logf = np.log(f)

        # The virtual partial fugacities specify an IAST state with the same
        # two adsorbed amounts. Solve for both using the ideal Jacobian matrix.
        def equations(u):
            if not np.isfinite(u).all() or np.max(np.abs(u)) >= 650:
                raise ValueError("VEMC virtual fugacities exceed the numerical range.")
            s = self.ideal.state(np.exp(u))
            residual = u + _basis(s["n"]) @ self.coefficients - logf
            return residual, np.eye(2) + self._hessian(s["n"]) @ s["J"]

        candidates = []
        for shift in (np.array([0., 0.]), np.array([2., -2.]), np.array([-2., 2.])):
            try:
                solved = root(equations, logf + shift, jac=True, options={"xtol": 3e-11})
                if np.max(np.abs(equations(solved.x)[0])) > 2e-8:
                    continue
                s = self.ideal.state(np.exp(solved.x))
                n, ideal_j = s["n"], s["J"]
                lower = np.linalg.cholesky(ideal_j)
                curvature = np.eye(2) + lower.T @ self._hessian(n) @ lower
                np.linalg.cholesky(curvature)
                response = lower @ np.linalg.solve(curvature, lower.T)
                b, c112, c122 = self.coefficients
                n1, n2 = n
                psi = s["psi"] + n1*n2*(2*b + 3*c112*n1 + 3*c122*n2)
                candidates.append(dict(s, J=response, psi=psi,
                                       equilibrium_log_residual=float(np.max(np.abs(equations(solved.x)[0])))))
            except (ValueError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
                continue
        if not candidates:
            raise ValueError("No locally stable VEMC solution converged.")
        best = max(candidates, key=lambda s: s["psi"])
        distinct = []
        for item in candidates:
            if not any(np.allclose(item["n"], q, rtol=1e-6, atol=1e-10) for q in distinct):
                distinct.append(item["n"])
        return dict(best, distinct_stable_roots=len(distinct))


def fit_model(pure_fits, calibration):
    if calibration is None:
        raise ValueError("VEMC_T requires separate binary calibration data.")
    f, q = (np.asarray(data, dtype=float) for data in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or len(f) < 2
            or not np.isfinite(f).all() or np.any(f <= 0)
            or not np.isfinite(q).all() or np.any(q <= 0)):
        raise ValueError("VEMC calibration requires both positive loadings and fugacities at each state.")
    base = VEMC(pure_fits, [0., 0., 0.])
    design = np.vstack([_basis(row) for row in q])
    target = (np.log(f) - np.array([base.inverse_log(row) for row in q])).ravel()
    scales = np.linalg.norm(design, axis=0)
    fitted, _, rank, _ = np.linalg.lstsq(design/scales, target, rcond=1e-12)
    if rank < 3:
        raise ValueError("Binary data do not identify all three VEMC coefficients.")
    return VEMC(pure_fits, fitted/scales)


def train(workflow, pure, calibration=None):
    """Fit at one temperature and return (q1, q2, outside_pure_range)."""
    if workflow not in IDS or len(pure) != 2:
        raise ValueError("VEMC_T requires two pure-component isotherms.")
    fits = [fit_pure("toth", f, q) for f, q in pure]
    model = fit_model([PureIsotherm("T", fit.parameters) for fit in fits], calibration)

    def predict(fugacity):
        state = model.state(fugacity)
        outside = any(p > 0 and (p < fit.f_min*(1-1e-10) or p > fit.f_max*(1+1e-10))
                      for p, fit in zip(state["P0"], fits))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
