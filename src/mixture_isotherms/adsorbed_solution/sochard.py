"""Sochard et al., AIChE J. (2010), https://doi.org/10.1002/aic.12220.

Eqs. 4–11 use RAST with activities independent of spreading pressure. The
total loading has no excess inverse-loading contribution. Nonideal
coefficients can persist at vanishing loading, so these empirical routes
need an independent check at the dilute end. Fits are at a single T.
"""
import numpy as np
from scipy.optimize import least_squares

from ..core._solution import DampedWilsonRAST, IASTModel, PureIsotherm
from .activity import _best_fit
from ..core.models import fit_pure

IDS = {"RAST_T_Sochard_NRTL", "RAST_T_Sochard_UNIQUAC"}


class CompositionRAST(DampedWilsonRAST):
    """RAST equilibrium solver with a composition-only excess Gibbs energy."""

    def _activity_derivatives(self, x, psi):
        # Composition derivative at x2=1-x1, retaining all significant digits
        # by complex-step differentiation of the analytical log activities.
        h = 1.e-20
        perturbed = x + np.array([1j*h, -1j*h])
        gradient = self.log_activities(perturbed).imag/h
        curvature = 1 + x[0]*x[1]*(gradient[0]-gradient[1])
        return self.log_activities(x), np.zeros(2), 0., curvature


class OrdinaryNRTLRAST(CompositionRAST):
    """Eqs. 19–21: tau_ij=(g_ij-g_jj)/RT and symmetric fitted alpha."""

    def __init__(self, pure, tau12, tau21, alpha):
        if not np.isfinite([tau12, tau21, alpha]).all() or alpha < 0:
            raise ValueError("Ordinary NRTL requires finite tau12, tau21 and nonnegative alpha.")
        self.tau = np.array([[0., tau12], [tau21, 0.]])
        self.alpha = float(alpha)
        self.g = np.exp(-alpha*self.tau)
        if not np.isfinite(self.g).all() or (self.g == 0).any():
            raise ValueError("NRTL interaction factors exceed floating point range.")
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    def _ideal_limit(self):
        return np.all(self.tau == 0)

    def log_activities(self, x):
        x = np.asarray(x)
        denominator = x @ self.g
        local_mean = (x @ (self.tau*self.g))/denominator
        return local_mean + (self.g*(self.tau-local_mean)) @ (x/denominator)


class OrdinaryUNIQUACRAST(CompositionRAST):
    """Eqs. 12–18: use positive tau_ij=exp[-(u_ij-u_jj)/RT], r_i, q_i."""

    def __init__(self, pure, tau12, tau21, volume_parameters, surface_parameters):
        self.r = np.array(volume_parameters, dtype=float)
        self.q = np.array(surface_parameters, dtype=float)
        if (self.r.shape != (2,) or self.q.shape != (2,)
                or not np.isfinite(self.r).all() or not np.isfinite(self.q).all()
                or (self.r <= 0).any() or (self.q <= 0).any()):
            raise ValueError("UNIQUAC requires two positive structural volumes r_i and areas q_i.")
        if not np.isfinite([tau12, tau21]).all() or tau12 <= 0 or tau21 <= 0:
            raise ValueError("UNIQUAC interaction factors tau12, tau21 must be finite and positive.")
        self.tau = np.array([[1., tau12], [tau21, 1.]])
        # Standard UNIQUAC lattice coordination z = 10, as in Sochard et al.
        self.ell = 5*(self.r-self.q) - (self.r-1)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    def _ideal_limit(self):
        return self.r[0] == self.r[1] and self.q[0] == self.q[1] and np.all(self.tau == 1)

    def log_activities(self, x):
        x = np.asarray(x)
        phi_over_x = self.r/(x @ self.r)
        theta_over_x = self.q/(x @ self.q)
        theta = x*theta_over_x
        sums = theta @ self.tau
        combinatorial = (np.log(phi_over_x) + 5*self.q*np.log(theta_over_x/phi_over_x)
                         + self.ell - phi_over_x*(x @ self.ell))
        residual = self.q*(1 - np.log(sums) - self.tau @ (theta/sums))
        return combinatorial + residual


def fit_model(workflow, pure_fits, calibration, *, volume_parameters=None, surface_parameters=None):
    """Fit the original relative-loading least-squares objective (Eq. 23).

    Zero observed loadings cannot enter the published relative criterion.
    UNIQUAC requires independent dimensionless r_i, q_i for both species.
    """
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or (f <= 0).any() or (q <= 0).any() or len(np.unique(f, axis=0)) < 2):
        raise ValueError("Provide two or more distinct binary conditions with positive loadings of both gases.")
    pure_fits = tuple(pure_fits)
    ideal = IASTModel(pure_fits)
    if workflow == "RAST_T_Sochard_NRTL":
        def factory(v):
            return OrdinaryNRTLRAST(pure_fits, v[0], v[1], v[2])

        # tau and alpha can be strongly correlated. Cover both orientations of
        # a large interaction, with alpha*tau initially of order one or larger.
        strong = 100.
        # Seed finite tau*G (0.5) even when the bare tau is large.
        weak_damping = np.log(strong/.5)/strong
        starts = [[0, 0, .3], [-2, 2, .3], [2, -2, .3],
                  [.25, strong, weak_damping], [strong, .25, weak_damping],
                  [0, strong, .8], [strong, 0, .8]]
        bounds = ([-150, -150, 0], [150, 150, 1])
    elif workflow == "RAST_T_Sochard_UNIQUAC":
        # Validate r_i and q_i before optimization; no group or gas defaults.
        OrdinaryUNIQUACRAST(pure_fits, 1, 1, volume_parameters, surface_parameters)

        def factory(v):
            return OrdinaryUNIQUACRAST(pure_fits, *np.exp(v), volume_parameters, surface_parameters)

        starts = [[0, 0], [-1, 1], [1, -1], [-2, -2], [2, 2]]
        bounds = [[-15, -15], [15, 15]]
    else:
        raise ValueError(f"Unknown Sochard workflow {workflow!r}.")

    def residual(v):
        model = factory(v)
        model.ideal = ideal
        try:
            pred = np.array([model(fugacity) for fugacity in f])
            return ((pred-q)/q).ravel()
        except (ValueError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
            return np.full(q.size, 1.e5)

    if workflow == "RAST_T_Sochard_NRTL":
        # Screen the orientations before refinement. Include the alpha=0
        # regular-solution limit, where only tau12+tau21 is identifiable.
        def symmetric_residual(v):
            return residual([v[0]/2, v[0]/2, 0.])

        symmetric = _best_fit(symmetric_residual, [[0.]], [[-30.], [30.]])
        symmetric_parameters = [symmetric[0]/2, symmetric[0]/2, 0.]
        best = np.asarray(symmetric_parameters)
        best_error = np.linalg.norm(residual(best))
        initial_errors = [np.linalg.norm(residual(s)) for s in starts]
        for index in np.argsort(initial_errors):
            if initial_errors[index] >= 1.e5:
                continue
            fit = least_squares(residual, starts[index], bounds=bounds, x_scale="jac",
                                ftol=1.e-7, xtol=1.e-7, gtol=1.e-7, max_nfev=150)
            error = np.linalg.norm(fit.fun)
            # Keep a start that stops at the evaluation limit too: it may have the lowest error.
            if error < best_error:
                best, best_error = fit.x, error
                if error < 1.e-9:
                    break
        return factory(best)
    return factory(_best_fit(residual, starts, bounds))


def train(workflow, pure, calibration=None, *, volume_parameters=None, surface_parameters=None):
    """Fit pure Toth (0.1 ≤ t ≤ 5) and calibrate mixing parameters at fixed T."""
    if len(pure) != 2:
        raise ValueError("Two pure-component isotherms are required.")
    fits = [fit_pure("toth_wide", f, q) for f, q in pure]
    pure_fits = [PureIsotherm("T", fit.parameters) for fit in fits]
    model = fit_model(workflow, pure_fits, calibration, volume_parameters=volume_parameters,
                      surface_parameters=surface_parameters)

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(p > 0 and (p < fit.f_min*(1-1e-10) or p > fit.f_max*(1+1e-10))
                      for p, fit in zip(state["P0"], fits))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    predict.fitted_model = model
    return predict
