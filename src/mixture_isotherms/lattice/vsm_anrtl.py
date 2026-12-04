"""Santos et al. VSM–aNRTL, Sep. Purif. Technol. 342 (2024), 127000.

Pure Eqs. 7 and 10–12, mixture Eqs. 16–17 and 24–29. Fugacities in
bar, loadings in mol/kg. All binary interactions follow from unary fits.
"""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import expit

from .vacancy import VacancyPrediction, _training_data


@dataclass(frozen=True)
class UnaryVSM:
    """Parameters are Q [mol/kg], Henry coefficient [mol/kg/bar], and τ_vi [-].

    The order vi is vacancy first, gas second. The pure equation gives
    dq/df → H at zero fugacity, fixing the units of K in thesis Eq. 2.57.
    """

    capacity: float
    henry: float
    tau_vi: float
    alpha: float = 0.3

    def __post_init__(self):
        params = (self.capacity, self.henry, self.tau_vi, self.alpha)
        if (not np.isfinite(params).all() or self.capacity <= 0 or self.henry <= 0
                or self.alpha < 0):
            raise ValueError("Specify positive Q and H, finite tau_vi, and nonnegative alpha.")
        with np.errstate(over="ignore", under="ignore", divide="ignore", invalid="ignore"):
            g = np.exp(-self.alpha * self.tau_vi)
            cmax = self.tau_vi * (1 / g - g)
        if not np.isfinite(cmax):
            raise ValueError("The vacancy–gas interaction exceeds floating point range.")
        object.__setattr__(self, "_g", g)
        object.__setattr__(self, "_cmax", cmax)

    def _correction(self, theta):
        g = self._g
        d = g * (1 - theta) + theta
        return (self.tau_vi / g) * ((1 - g) * theta / d) * (1 + g / d)

    @classmethod
    def from_table(cls, temperature, capacity, b0, heat_over_r, tabulated_energy_over_r,
                   *, sign_convention, reference_temperature=273.):
        """Convert Table 5 at T [K], specifying 'eq_11' or 'figure_6'.

        Equation 11 identifies the tabulated energy with tau_iv*T. The
        plotted curves instead use the tabulated number as tau_vi*T.
        """
        if temperature <= 0 or reference_temperature <= 0:
            raise ValueError("Use positive absolute temperatures in kelvin.")
        if sign_convention not in {"eq_11", "figure_6"}:
            raise ValueError("Specify the Table 5 sign convention: 'eq_11' or 'figure_6'.")
        henry = b0 * np.exp(heat_over_r * (1 / temperature - 1 / reference_temperature))
        tau_vi = tabulated_energy_over_r / temperature
        return cls(capacity, henry, -tau_vi if sign_convention == "eq_11" else tau_vi)

    def loading(self, fugacity_bar):
        """Return equilibrium pure uptake [mol/kg] at nonnegative fugacity [bar]."""
        f = np.asarray(fugacity_bar, dtype=float)
        if not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Pure-component fugacity must be finite and nonnegative.")
        output = np.zeros(f.shape)
        positive = f > 0
        target = np.log(f[positive]) + np.log(self.henry) - np.log(self.capacity)
        odds = target.copy()
        for _ in range(30):
            theta = expit(odds)
            error = odds + self._correction(theta) - target
            if np.all(abs(error) < 1e-10):
                break
            d = self._g * expit(-odds) + theta
            slope = 2 * self.tau_vi * self._g * (1 - self._g) / d**3
            odds -= np.clip(error / (1 + slope * theta * expit(-odds)), -4., 4.)
        error = odds + self._correction(expit(odds)) - target
        for i in np.flatnonzero(abs(error) > 1e-9):
            def residual(u):
                return u - target[i] + self._correction(expit(u))

            odds[i] = brentq(residual, target[i] - self._cmax - 1., target[i] + 1.)
        output[positive] = self.capacity * expit(odds)
        return output.item() if f.ndim == 0 else output


class Prediction(VacancyPrediction):
    """Unary parameter rows are (Q, H, tau_vi) at the chosen temperature."""

    def __post_init__(self):
        if self.workflow != "VSM_aNRTL" or np.shape(self.parameters) != (2, 3):
            raise ValueError("Supply two unary parameter rows for VSM_aNRTL.")
        unary = tuple(UnaryVSM(*row) for row in self.parameters)
        windows = np.asarray(self.fit_ranges_bar)
        if (windows.shape != (2, 2) or not np.isfinite(windows).all()
                or np.any(windows <= 0) or np.any(windows[:, 1] < windows[:, 0])):
            raise ValueError("Supply both pure-component fugacity ranges in bar.")
        energy = np.array([-gas.tau_vi for gas in unary] + [0.])
        tau = energy[:, None] - energy[None, :]
        g = np.exp(-.3 * tau)
        object.__setattr__(self, "_unary", unary)
        object.__setattr__(self, "_gij", g)
        object.__setattr__(self, "_activity_terms", tau * (g - 1.))
        object.__setattr__(self, "_cap", np.array([gas.capacity for gas in unary]))
        object.__setattr__(self, "_log_q_over_h",
                           np.array([np.log(gas.capacity / gas.henry) for gas in unary]))

    def pure_loading(self, component, fugacity_bar):
        return self._unary[component].loading(fugacity_bar)

    def _from_odds(self, u):
        # u are the two log odds relative to a vacancy. x excludes vacancies;
        # Y includes them and is the composition entering the aNRTL activities.
        odds = np.logaddexp(u[:, 0], u[:, 1])
        x = np.exp(u - odds[:, None])
        theta = expit(odds)
        Y = np.column_stack((theta[:, None] * x, expit(-odds)))
        cap_mix = x @ self._cap
        gamma_log = ((Y / (Y @ self._gij))**2) @ self._activity_terms.T
        ln_av = gamma_log[:, 2] - np.logaddexp(0., odds)
        av_per_theta = np.divide(ln_av, theta, out=-np.ones_like(theta), where=theta > 0)
        logf = (self._log_q_over_h + u + gamma_log[:, :2] - self._activity_terms[:2, 2]
                - gamma_log[:, 2, None]
                + (self._cap / cap_mix[:, None] - 1) * av_per_theta[:, None])
        return logf, (theta * cap_mix)[:, None] * x

    def _mixture_state(self, u):
        logf, q = self._from_odds(np.asarray(u)[None, :])
        return logf[0], q[0]

    def states(self, fugacity):
        f = np.asarray(fugacity, dtype=float)
        if f.ndim != 2 or f.shape[1] != 2 or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("Supply an N by 2 array of nonnegative fugacities in bar.")
        window = np.asarray(self.fit_ranges_bar)
        extra = np.any((f > 0) & ((f < window[:, 0]) | (f > window[:, 1])), axis=1)
        mix = (f > 0).all(axis=1)
        q = np.zeros_like(f)
        for i in range(2):
            edge = ~mix & (f[:, i] > 0)
            q[edge, i] = self.pure_loading(i, f[edge, i])
        if not np.any(mix):
            return q, extra
        target = np.log(f[mix])
        u = target - self._log_q_over_h
        step = 1e-5 * np.eye(2)
        for _ in range(25):
            logf, qm = self._from_odds(u)
            err = logf - target
            if np.all(abs(err) < 1e-9):
                break
            dx = (self._from_odds(u + step[0])[0] - logf) / 1e-5
            dy = (self._from_odds(u + step[1])[0] - logf) / 1e-5
            det = dx[:, 0] * dy[:, 1] - dx[:, 1] * dy[:, 0]
            valid = abs(det) > 1e-12
            delta = err.copy()
            delta[valid, 0] = ((dy[:, 1] * err[:, 0] - dy[:, 0] * err[:, 1]) / np.where(valid, det, 1.))[valid]
            delta[valid, 1] = ((dx[:, 0] * err[:, 1] - dx[:, 1] * err[:, 0]) / np.where(valid, det, 1.))[valid]
            u -= delta / np.maximum(1., np.max(abs(delta), axis=1) / 3.)[:, None]
        logf, qm = self._from_odds(u)
        fallback = np.max(abs(logf - target), axis=1) > 1e-8
        for i in np.flatnonzero(fallback):
            qm[i] = self(np.exp(target[i]))[:2]
        q[mix] = qm
        return q, extra


def train(workflow, pure, calibration=None):
    """Isothermal fit of Q, H and τ_vi per gas using squared loading errors.

    The prospective benchmark fits each temperature independently. Table 5
    in the publication instead imposes Eq. 7 across several temperatures.
    """
    if workflow != "VSM_aNRTL" or len(pure) != 2 or calibration is not None:
        raise ValueError("VSM_aNRTL uses only the two pure-component isotherms.")
    parameters, windows = [], []
    for dataset in pure:
        p, q = _training_data(dataset, 3)
        scale = q.max()
        first = np.flatnonzero(q > 0)[0]
        lower = [np.log(scale * 1.000001), -20., -12.]
        upper = [np.log(max(100., 20 * scale)), 20., 12.]

        def residual(v):
            return (UnaryVSM(np.exp(v[0]), np.exp(v[1]), v[2]).loading(p) - q) / scale

        best = None
        for factor, tau in ((1.15, -2.), (1.15, 2.), (3., -5.), (3., 5.)):
            initial = np.array([np.log(scale * factor), np.log(q[first] / p[first]), tau])
            initial = np.clip(initial, np.asarray(lower) + 1e-7, np.asarray(upper) - 1e-7)
            opt = least_squares(residual, initial, bounds=(lower, upper), max_nfev=400,
                                ftol=1e-10, xtol=1e-10, gtol=1e-9)
            if opt.success and (best is None or opt.cost < best.cost):
                best = opt
            if best is not None and best.cost < 1e-23:
                break
        if best is None:
            raise ValueError("Pure VSM–aNRTL fit did not converge.")
        parameters.append((np.exp(best.x[0]), np.exp(best.x[1]), best.x[2]))
        windows.append((p[0], p[-1]))
    return Prediction(workflow, tuple(parameters), tuple(windows))
