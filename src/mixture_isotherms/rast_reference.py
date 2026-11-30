"""Binary RAST with ABC, three-suffix Margules, modified van Laar or SPD-aNRTL.

Thermodynamic equations: https://doi.org/10.1002/aic.690470520 (Eq. 24),
https://doi.org/10.1021/acsomega.0c04491 (Eqs. 8–9),
https://doi.org/10.1007/s10450-021-00324-w (Eqs. 20–23),
https://doi.org/10.1007/s10450-023-00414-x (Eqs. 3–7 and 25), and
https://doi.org/10.1021/acs.langmuir.4c02579 (Eqs. 9–14).
Fugacities are in bar. Reduced spreading pressure and component loadings
are in mol/kg. Fits use the two component loadings at one temperature.
"""
import math

import numpy as np
from scipy.constants import R

from ._solution import DampedWilsonRAST, IASTModel, PureIsotherm
from .activity import _best_fit
from .models import fit_pure


class ABCRAST(DampedWilsonRAST):
    """Siperstein–Myers Eq. 24. strength=(A+B*T)/(R*T), C in kg/mol."""

    def __init__(self, pure, strength, c):
        if not np.isfinite([strength, c]).all() or c <= 0:
            raise ValueError("ABC needs a finite strength and positive C in kg/mol.")
        self.strength = float(strength)
        self.c = float(c)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    @classmethod
    def from_temperature_law(cls, pure, *, a_j_mol, b_j_mol_k, c_kg_mol, temperature_k):
        if not math.isfinite(temperature_k) or temperature_k <= 0:
            raise ValueError("Temperature must be finite and positive in K.")
        return cls(pure, (a_j_mol/temperature_k + b_j_mol_k)/R, c_kg_mol)

    def _ideal_limit(self):
        return self.strength == 0

    def _activity_derivatives(self, x, psi):
        x1, x2 = x
        decay = math.exp(-self.c*psi)
        strength = self.strength * -math.expm1(-self.c*psi)
        slope = self.strength * self.c * decay
        partial_molar = np.array([x2*x2, x1*x1])
        return (strength*partial_molar, slope*partial_molar,
                -self.c*slope*x1*x2, 1 - 2*x1*x2*strength)


class Margules3RAST(DampedWilsonRAST):
    """Krishna–van Baten Eqs. 8–9. A12 and A21 are dimensionless, C in kg/mol."""

    def __init__(self, pure, a12, a21, c):
        if not np.isfinite([a12, a21, c]).all() or c <= 0:
            raise ValueError("Three-suffix Margules needs finite A12 and A21 and positive C.")
        self.parameters = np.array([a12, a21, c], dtype=float)
        self.parameters.setflags(write=False)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    def _ideal_limit(self):
        return np.all(self.parameters[:2] == 0.)

    def _liquid_activity(self, x):
        a12, a21, _ = self.parameters
        x1, x2 = x
        difference = a21 - a12
        strength = a12*x2 + a21*x1
        excess = x1*x2*strength
        activities = np.array([x2**2*(a12 + 2*difference*x1),
                               x1**2*(a21 - 2*difference*x2)])
        # Thermodynamic factor 1 + x1*x2*d²(gE/RT)/dx1² before pressure damping.
        curvature = 1 + 2*x1*x2*((x2-x1)*difference - strength)
        return activities, excess, curvature


class SPDaNRTLRAST(DampedWilsonRAST):
    """Vyawahare et al. Eq. 25. beta=1/q_phi is fixed by the adsorbent."""

    def __init__(self, pure, tau_infinity, site_capacity):
        if not np.isfinite(tau_infinity):
            raise ValueError("SPD-aNRTL needs a finite saturation interaction parameter.")
        if site_capacity is None or not np.isfinite(site_capacity) or site_capacity <= 0:
            raise ValueError("SPD-aNRTL requires positive reference-molecule site capacity in mol/kg.")
        self.tau_infinity = float(tau_infinity)
        self.beta = 1/float(site_capacity)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    @classmethod
    def from_temperature_law(cls, pure, *, b12_k, site_capacity, temperature_k):
        if not math.isfinite(temperature_k) or temperature_k <= 0:
            raise ValueError("Temperature must be finite and positive in K.")
        return cls(pure, b12_k/temperature_k, site_capacity)

    def _ideal_limit(self):
        return self.tau_infinity == 0

    def _activity_derivatives(self, x, psi):
        x1, x2 = x
        decay = math.exp(-self.beta*psi)
        t = self.tau_infinity * -math.expm1(-self.beta*psi)
        dt = self.tau_infinity * self.beta * decay
        # For tau21=-tau12 and G=exp(-alpha*t), gE/RT=x1*x2*k/d.
        # Differentiate with respect to t before applying dt/dpsi.
        alpha = 0.3
        g_minus_one = math.expm1(-alpha*t)
        g = math.exp(-alpha*t)
        d = x2 + x1*g
        k = t*g_minus_one
        dg = -alpha*g
        dd = x1*dg
        dk = g_minus_one + t*dg
        ddk = (2-alpha*t)*dg
        ratio = k/d
        ratio_t = (dk-ratio*dd)/d
        ratio_tt = (ddk + alpha*ratio*dd - 2*ratio_t*dd)/d
        curvature = 1 - 2*x1*x2*ratio*g/d**2
        weights = np.array([x2*x2, x1*x1*g])
        activities = weights * (k/d**2)
        activities_t = weights * ((dk - 2*ratio*dd)/d**2)
        activities_t[1] -= alpha*activities[1]
        excess_psi2 = x1*x2*(ratio_tt*dt**2 - self.beta*ratio_t*dt)
        return activities, activities_t*dt, excess_psi2, curvature


class VanLaarRAST(DampedWilsonRAST):
    """Luberti et al. Eqs. 20–23. A12 and A21 share a sign on the full composition interval."""

    def __init__(self, pure, a12, a21, b):
        if (not np.isfinite([a12, a21, b]).all() or b <= 0
                or np.sign(a12) != np.sign(a21)):
            raise ValueError("Use finite van Laar A12 and A21 of the same sign and positive B.")
        self.parameters = np.array([a12, a21, b], dtype=float)
        self.parameters.setflags(write=False)
        self.pure = tuple(pure)
        self.ideal = IASTModel(self.pure)

    def _ideal_limit(self):
        return self.parameters[0] == 0

    def _liquid_activity(self, x):
        a12, a21, _ = self.parameters
        if a12 == 0:
            return np.zeros(2), 0., 1.
        x1, x2 = x
        denominator = a12*x1 + a21*x2
        ratio = a12*a21/denominator
        activities = np.array([a12*(a21*x2/denominator)**2, a21*(a12*x1/denominator)**2])
        return activities, ratio*x1*x2, 1-2*x1*x2*ratio**2/denominator


def fit_model(workflow, pure_fits, calibration, *, site_capacity=None):
    """Fit the fixed pure models to both component loadings at one temperature.

    ABC identifies only (A+B*T)/(R*T) and C at this temperature. SPD-aNRTL
    fits tau12 at saturation and fixes beta from the supplied capacity.
    """
    if workflow not in {"RAST_DSL_ABC", "RAST_DSL_vanLaar", "RAST_DSL_SPD_aNRTL", "RAST_DSL_Margules3"}:
        raise ValueError(f"Unknown RAST workflow {workflow!r}.")
    if calibration is None:
        raise ValueError("Supply separate binary calibration loadings.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or f.shape != q.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f <= 0) or np.any(q < 0) or len(np.unique(f, axis=0)) < 2):
        raise ValueError("Supply component loadings at two or more distinct binary conditions.")
    scale = np.sqrt(np.mean(q*q, axis=0))
    if np.any(scale == 0):
        raise ValueError("Both components need a positive calibration loading.")
    pure_fits = tuple(pure_fits)
    shared_ideal = IASTModel(pure_fits)

    if workflow == "RAST_DSL_ABC":
        # C is fitted on a log scale. Initially C*mean(total loading) = 1.
        log_c = -math.log(q.sum(axis=1).mean())
        starts = [(0, log_c), (-2, log_c), (1, log_c), (-5, log_c-2), (1, log_c-2)]
        bounds = [[-20, math.log(.001)], [20, math.log(1000)]]

        def make_model(v):
            return ABCRAST(pure_fits, v[0], math.exp(v[1]))
    elif workflow == "RAST_DSL_Margules3":
        log_c = -math.log(q.sum(axis=1).mean())
        starts = [(0, 0, log_c), (-3, -.5, log_c), (-.5, -3, log_c), (1, -1, log_c), (-1, 1, log_c)]
        bounds = [[-20, -20, math.log(.001)], [20, 20, math.log(1000)]]

        def make_model(v):
            return Margules3RAST(pure_fits, v[0], v[1], math.exp(v[2]))
    elif workflow == "RAST_DSL_vanLaar":
        # Signed geometric mean and log ratio cover both smooth sign branches
        # and include the exact ideal limit without a pole in composition.
        log_b = -math.log(q.sum(axis=1).mean())
        starts = [(0, 0, log_b), (-2, 0.7, log_b), (-2, -0.7, log_b),
                  (1, 0.7, log_b), (1, -0.7, log_b)]
        bounds = [[-20, -5, math.log(.001)], [20, 5, math.log(1000)]]

        def make_model(v):
            ratio = math.exp(v[1]/2)
            return VanLaarRAST(pure_fits, v[0]*ratio, v[0]/ratio, math.exp(v[2]))
    else:
        # Guard this required input before entering numerical optimization.
        SPDaNRTLRAST(pure_fits, 0, site_capacity)
        starts, bounds = [(0,), (-2,), (2,), (-6,), (6,)], [[-12], [12]]

        def make_model(v):
            return SPDaNRTLRAST(pure_fits, v[0], site_capacity)

    def residual(v):
        model = make_model(v)
        model.ideal = shared_ideal
        try:
            predicted = np.array([model(fugacity) for fugacity in f])
            return ((predicted - q)/scale).ravel()
        except (ValueError, OverflowError, FloatingPointError, np.linalg.LinAlgError):
            return np.full(q.size, 1.e5)

    return make_model(_best_fit(residual, starts, bounds))


def train(workflow, pure, calibration=None, *, site_capacity=None):
    """Return predictor (q1, q2, outside_pure_range) after two fixed DSL fits."""
    if len(pure) != 2:
        raise ValueError("Two pure isotherms are required.")
    fits = [fit_pure("dsl", f, q) for f, q in pure]
    dsl = [PureIsotherm("DSL", fit.parameters) for fit in fits]
    model = fit_model(workflow, dsl, calibration, site_capacity=site_capacity)

    def predict(fugacities):
        state = model.state(fugacities)
        outside = any(p > 0 and (p < fit.f_min*(1-1e-10) or p > fit.f_max*(1+1e-10))
                      for p, fit in zip(state["P0"], fits))
        return float(state["n"][0]), float(state["n"][1]), bool(outside)

    return predict
