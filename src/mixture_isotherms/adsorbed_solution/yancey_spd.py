"""Single-isobar, binary DSL–RAST composition with Talu's SPD activity coefficient model.

Yancey et al., Langmuir 38 (2022), doi:10.1021/acs.langmuir.2c01491,
Eqs. 22 and 31–34 and Tables 2–3. The fitted interaction factors carry
implicit spreading-pressure dependence. A single set does not specify the
pressure derivatives needed for the total or component loadings (Eq. 37).
"""
from dataclasses import dataclass
import math

import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import brentq, least_squares
from scipy.special import expit

from ..core.models import FittedPure, fit_pure


def _log_gamma(x1, x2, s1, s2, alpha12, alpha21):
    """Yancey Eqs. 31–34 with alpha11 = alpha22 = 1 (SI Table S7)."""
    total = s1*x1 + s2*x2
    phi1, phi2 = s1*x1/total, s2*x2/total
    d1, d2 = phi1 + phi2*alpha21, phi1*alpha12 + phi2
    return (s1 * (1 - np.log(d1) - phi1/d1 - phi2*alpha12/d2),
            s2 * (1 - np.log(d2) - phi1*alpha21/d1 - phi2/d2))


def _single_phase(s1, s2, a12, a21):
    # For the composition equation to have a unique root, Gibbs energy of
    # mixing must be convex. Its dimensionless excess is -A ln(U/S)-B ln(V/S).
    # The sign of the full curvature is that of this polynomial on [0,1].
    x = Polynomial([0, 1])
    a, b = s1*x, s2*(1-x)
    s, u, v = a+b, a+a21*b, a12*a+b
    du, dv, ds = s1-a21*s2, a12*s1-s2, s1-s2
    den = u*u*v*v*s
    curvature = den + x*(1-x)*(
        (a*du**2 - 2*s1*du*u)*v*v*s
        + (b*dv**2 + 2*s2*dv*v)*u*u*s + ds**2*u*u*v*v)
    extrema = curvature.deriv().roots()
    candidates = [0., 1., *(z.real for z in extrema if abs(z.imag) < 1e-8 and 0 < z.real < 1)]
    # Evaluate the sign in the original rational expression; polynomial
    # coefficients can suffer cancellation near x = 1 for unequal sizes.
    for xi in candidates:
        aa, bb = s1*xi, s2*(1-xi)
        ss, uu, vv = aa+bb, aa+a21*bb, a12*aa+bb
        excess = (aa*(du/uu)**2 - 2*s1*du/uu + bb*(dv/vv)**2
                  + 2*s2*dv/vv + ds**2/ss)
        if 1 + xi*(1-xi)*excess <= 1e-12:
            return False
    return True


@dataclass(frozen=True)
class SingleIsobarSPD:
    """Composition-only equilibrium predictor at one T and total pressure.

    Parameters (s1, s2, alpha12, alpha21) are positive and dimensionless.
    Component order must match the DSL fits. Inputs are ideal partial
    pressures in bar. A zero total pressure has no adsorbed composition.
    """
    fits: tuple
    pressure_bar: float
    parameters: tuple

    def __post_init__(self):
        if len(self.fits) != 2 or any(not isinstance(p, FittedPure) or p.method != "dsl"
                                      for p in self.fits):
            raise ValueError("Single-isobar SPD requires two DSL pure-component fits.")
        if not math.isfinite(self.pressure_bar) or self.pressure_bar <= 0:
            raise ValueError("A positive finite calibration pressure in bar is required.")
        pars = tuple(float(p) for p in self.parameters)
        if len(pars) != 4 or any(not math.isfinite(p) or p <= 0 for p in pars):
            raise ValueError("SPD requires four positive parameters: s1, s2, alpha12, alpha21.")
        if not _single_phase(*pars):
            raise ValueError("These SPD parameters do not describe one stable adsorbed phase.")
        object.__setattr__(self, "parameters", pars)
        object.__setattr__(self, "fits", tuple(self.fits))

    def composition(self, partial_f_bar):
        """Return (x1, x2, pure_extrapolated). Component loadings are unavailable."""
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or np.any(f < 0) or not np.isfinite(f).all():
            raise ValueError("Supply two finite nonnegative partial pressures in bar.")
        if not math.isclose(float(f.sum()), self.pressure_bar, rel_tol=1e-8):
            raise ValueError("SPD composition applies only to the positive calibration isobar.")
        if np.any(f == 0):
            i = int(f[1] > 0)
            return float(i == 0), float(i == 1), self.fits[i]._outside(math.log(f[i]))
        logf = np.log(f)

        def reference_pressures(logit):
            x1, x2 = expit(logit), expit(-logit)
            g1, g2 = _log_gamma(x1, x2, *self.parameters)
            return (logf[0] + np.logaddexp(0, -logit) - g1,
                    logf[1] + np.logaddexp(0, logit) - g2)

        def difference(logit):
            p1, p2 = reference_pressures(logit)
            return self.fits[0]._value(p1, True) - self.fits[1]._value(p2, True)

        centre = float(logf[0]-logf[1])
        half = 4.
        for _ in range(22):
            lo, hi = centre-half, centre+half
            if difference(lo) >= 0 >= difference(hi):
                break
            half *= 2
        else:
            raise ValueError("Could not bracket the SPD equilibrium composition.")
        z = brentq(difference, lo, hi, xtol=1e-12)
        p1, p2 = reference_pressures(z)
        return float(expit(z)), float(expit(-z)), self.fits[0]._outside(p1) or self.fits[1]._outside(p2)


def train(pure, calibration, *, log_parameter_limit=5.):
    """Fit the SPD composition relation at one isobar from paired binary q.

    Supply either two unary data sets (f, q) or two existing DSL FittedPure
    objects to preserve an independently established pure-component isotherm fit.
    The binary observations supply x_i = q_i/sum(q); total uptake carries no
    regression weight. Unlike the original Table 2 fit to derived activities,
    this uses the equal-spreading-pressure residual at measured compositions.
    Each positive mixed composition supplies one independent scalar residual
    for the four adjustable parameters. Pure endpoints give no constraint.
    Each parameter is bounded between exp(-log_parameter_limit) and
    exp(log_parameter_limit); hitting a bound precludes a physical parameter
    interpretation. This search range is numerical, not a thermodynamic limit.
    """
    if calibration is None:
        raise ValueError("SPD needs calibration at one isobar or published SPD parameters.")
    if not math.isfinite(log_parameter_limit) or not 1.5 <= log_parameter_limit <= 10.:
        raise ValueError("Supply a finite SPD log parameter search limit between 1.5 and 10.")
    f, q = (np.asarray(v, dtype=float) for v in calibration)
    if (f.ndim != 2 or f.shape[1] != 2 or q.shape != f.shape or not f.size
            or not np.isfinite(f).all() or not np.isfinite(q).all()
            or np.any(f < 0) or np.any(q < 0)):
        raise ValueError("Invalid binary partial pressures or component loadings.")
    total = f.sum(axis=1)
    if not np.all(np.isclose(total, total[0], rtol=1e-8, atol=0)) or total[0] <= 0:
        raise ValueError("SPD calibration compositions must be at one positive isobar.")
    mixed = np.all(f > 0, axis=1)
    if np.any(q[mixed] <= 0) or np.any(q[f == 0] != 0):
        raise ValueError("SPD needs positive mixture loadings and zero absent-component loading.")
    if len(np.unique(f[mixed, 0]/total[mixed])) < 4:
        raise ValueError("Four free SPD parameters require at least four distinct mixed compositions.")
    pure = tuple(pure)
    if len(pure) != 2:
        raise ValueError("Supply two pure-component isotherms.")
    if any(isinstance(p, FittedPure) for p in pure):
        if not all(isinstance(p, FittedPure) and p.method == "dsl" for p in pure):
            raise ValueError("Supply either two DSL fits or two raw pure-component isotherms.")
        fits = pure
    else:
        fits = tuple(fit_pure("dsl", *data) for data in pure)
    f, q = f[mixed], q[mixed]
    x = q/q.sum(axis=1)[:, None]
    logp_ideal = np.log(f) - np.log(x)

    def mismatch(log_pars):
        lg1, lg2 = _log_gamma(x[:, 0], x[:, 1], *np.exp(log_pars))
        psis = []
        for i, lg in enumerate((lg1, lg2)):
            logp = logp_ideal[:, i]-lg
            qs, bs = fits[i].parameters[::2], fits[i].parameters[1::2]
            psis.append(sum(cap*np.logaddexp(0., np.log(b)+logp) for cap, b in zip(qs, bs)))
        return (psis[0]-psis[1]) / (psis[0]+psis[1])

    best = None
    for start in ((1., 1., .65, 1.7), (1., 1., 1.7, .65),
                  (2., .25, .7, 2.), (.25, 2., 2., .7), (1., 1., .65, .65)):
        opt = least_squares(mismatch, np.log(start), bounds=(-log_parameter_limit, log_parameter_limit),
                            max_nfev=800, ftol=1e-11, xtol=1e-11, gtol=1e-11)
        if (not opt.success or np.linalg.matrix_rank(opt.jac, tol=1e-8) < 4
                or (best is not None and opt.cost >= best.cost)):
            continue
        if _single_phase(*np.exp(opt.x)):
            best = opt
            if best.cost < 1e-19:
                break
    if best is None:
        raise ValueError("The single-isobar compositions do not identify a stable four-parameter SPD fit.")
    return SingleIsobarSPD(fits, float(total[0]), tuple(np.exp(best.x)))
