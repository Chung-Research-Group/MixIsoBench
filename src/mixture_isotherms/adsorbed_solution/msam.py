"""Binary multispace adsorption model of Jensen et al. (1997).

The two physical spaces are the wall-adjacent layer (I) and the material
adsorbed on that layer (II). Equations 2–20 of doi:10.1021/la951510n use
pressure in bar and loading in mol/kg. The common wall fraction must be
supplied for the adsorbent. The authors used binary data to select it.
"""

from dataclasses import astuple, dataclass
import math

import numpy as np
from scipy.constants import R as GAS_CONSTANT
from scipy.integrate import solve_ivp
from scipy.special import expit

from ..core._solution import IASTModel, RouteDomainError, _fugacity


def _check_wall_fraction(value):
    if not np.isfinite(value) or not 0 < value <= 1:
        raise RouteDomainError("MSAM wall_fraction must lie in (0, 1].")


def _space_loading(pressure, henry, capacity, compressibility):
    # Eq. 2. C denotes the capacity assigned to this space.
    b = henry / capacity + compressibility
    return (henry * pressure / (1 + b * pressure)) * (1 + compressibility * pressure)


@dataclass(frozen=True)
class MSAMPure:
    """Single-temperature parameters: K_I and K_II (mol/kg/bar), a (mol/kg), κ (1/bar)."""

    henry_near: float
    henry_far: float
    capacity: float
    compressibility: float

    def __post_init__(self):
        if not all(map(math.isfinite, astuple(self))):
            raise RouteDomainError("MSAM pure-component parameters must be finite.")
        if min(self.henry_near, self.henry_far, self.capacity) <= 0 or self.compressibility < 0:
            raise RouteDomainError("MSAM needs positive Henry coefficients and capacity, and κ >= 0.")

    def loading(self, pressure_bar, wall_fraction):
        """Calculate the pure-component isotherm at one or more nonnegative pressures."""
        _check_wall_fraction(wall_fraction)
        pressure = np.asarray(pressure_bar, dtype=float)
        if not np.isfinite(pressure).all() or (pressure < 0).any():
            raise RouteDomainError("Pressure must be finite and nonnegative.")
        near_capacity = self.capacity * wall_fraction
        near = _space_loading(pressure, self.henry_near, near_capacity, self.compressibility)
        if wall_fraction == 1:
            return near
        far_capacity = self.capacity * (1 - wall_fraction)
        far = _space_loading(pressure, self.henry_far, far_capacity, self.compressibility)
        return near + (near / near_capacity) * far


@dataclass(frozen=True)
class MSAMTemperatureLaw:
    """Eqs. 17–20. Signed energies (J/mol), positive Henry prefactors, T in K.

    K = K0 exp(-E/(RT)), a = a0 + a1 T, κ = compression_slope / a.
    Capacity and compression_slope have units mol/kg and mol/kg/bar,
    respectively; capacity_slope_per_K has units mol/kg/K.
    """

    henry_near_prefactor: float
    energy_near_J_mol: float
    henry_far_prefactor: float
    energy_far_J_mol: float
    capacity_intercept: float
    capacity_slope_per_K: float
    compression_slope: float

    def __post_init__(self):
        if not all(map(math.isfinite, astuple(self))):
            raise RouteDomainError("The temperature-law parameters must be finite.")
        if min(self.henry_near_prefactor, self.henry_far_prefactor) <= 0 or self.compression_slope < 0:
            raise RouteDomainError("Henry prefactors must be positive and compression_slope nonnegative.")

    def at(self, temperature_K):
        """Evaluate a pure parameter set at a temperature with positive capacity."""
        if not math.isfinite(temperature_K) or temperature_K <= 0:
            raise RouteDomainError("Temperature must be positive and finite.")
        capacity = self.capacity_intercept + self.capacity_slope_per_K * temperature_K
        if not math.isfinite(capacity) or capacity <= 0:
            raise RouteDomainError("The capacity law has no positive finite capacity at this temperature.")
        rt = GAS_CONSTANT * temperature_K
        try:
            near = math.exp(math.log(self.henry_near_prefactor) - self.energy_near_J_mol / rt)
            far = math.exp(math.log(self.henry_far_prefactor) - self.energy_far_J_mol / rt)
        except OverflowError as exc:
            raise RouteDomainError("Unrepresentable Henry coefficient at this temperature.") from exc
        return MSAMPure(near, far, capacity, self.compression_slope / capacity)


@dataclass(frozen=True)
class _NearSpace:
    """Pure wall-layer loading and integral for the package's IAST solver."""

    henry: float
    capacity: float
    compressibility: float

    def evaluate_log(self, logp):
        pressure = math.exp(logp)
        b = self.henry / self.capacity + self.compressibility
        bp = b * pressure
        kp = self.compressibility * pressure
        q = self.henry * pressure / (1 + bp) * (1 + kp)
        slope = q * (1 / (1 + bp) + kp / (1 + kp))
        # Integral of q(p)/p from zero to pressure (Eq. 9).
        psi = (self.henry / b) * (kp + self.henry / (self.capacity * b) * math.log1p(bp))
        return q, slope, psi


class MSAMModel:
    """Two-space equilibrium at one temperature for ideal-gas partial pressures."""

    def __init__(self, pure, wall_fraction):
        self.pure = tuple(pure)
        if len(self.pure) != 2 or not all(isinstance(p, MSAMPure) for p in self.pure):
            raise RouteDomainError("MSAM expects two MSAMPure parameter sets at the same temperature.")
        _check_wall_fraction(wall_fraction)
        self.wall_fraction = wall_fraction
        self._k_near = np.array([p.henry_near for p in self.pure])
        self._sqrt_k_far = np.sqrt([p.henry_far for p in self.pure])
        self._kappa = np.array([p.compressibility for p in self.pure])
        capacity = np.array([p.capacity for p in self.pure])
        self._near_capacity = wall_fraction * capacity
        self._far_capacity = (1 - wall_fraction) * capacity
        self._near = IASTModel([
            _NearSpace(p.henry_near, p.capacity * wall_fraction, p.compressibility)
            for p in self.pure
        ])

    def state(self, partial_pressure_bar):
        """Return n (mol/kg), P0_near and P0_far (bar), all in species order.

        P0 is the virtual pure pressure at the endpoint in each space. Inactive
        species and a space with zero capacity have no P0 and are marked NaN.
        """
        partial = _fugacity(partial_pressure_bar)
        if not np.all(partial):
            loading = np.array([p.loading(f, self.wall_fraction) for p, f in zip(self.pure, partial)])
            near_p0 = np.where(partial > 0, partial, np.nan)
            far_p0 = near_p0.copy() if self.wall_fraction < 1 else np.full(2, np.nan)
            return {"n": loading, "P0_near": near_p0, "P0_far": far_p0}
        near = self._near.state(partial)
        if self.wall_fraction == 1:
            return {"n": near["n"], "P0_near": near["P0"], "P0_far": np.full(2, np.nan)}

        pressure = float(partial.sum())
        if not math.isfinite(pressure):
            raise RouteDomainError("Unrepresentable total pressure.")
        y = partial / pressure
        # Henry-limit compositions in the wall layer and in the outer space.
        near_henry = y * self._k_near
        x_near_zero = near_henry / near_henry.sum()
        far_henry = y * self._sqrt_k_far
        x_far_zero = far_henry / far_henry.sum()

        def effective_henry(x_near):
            # Eq. 12, geometric mean of the two far-space Henry constants.
            return self._sqrt_k_far * (x_near @ self._sqrt_k_far)

        def far_q0(total_p, x_far, x_near):
            return _space_loading(total_p * y / x_far, effective_henry(x_near),
                                  self._far_capacity, self._kappa)

        # Start where all virtual pure-pressure isotherms are in their
        # Henry limit. The ODE below integrates at fixed bulk composition.
        near_scale = (self._k_near / self._near_capacity + self._kappa) * (y / x_near_zero)
        far_scale = (effective_henry(x_near_zero) / self._far_capacity + self._kappa) * (y / x_far_zero)
        start_p = min(pressure, 1e-9 / max(near_scale.max(), far_scale.max()))
        x_far = x_far_zero
        if start_p < pressure:
            def logit_derivative(logp, logit):
                p = math.exp(logp)
                x = np.array([expit(logit[0]), expit(-logit[0])])
                q0 = far_q0(p, x, self._near.state(p * y)["x"])
                # Differentiate the two equal spreading pressures in Eq. 14:
                # d x_i / d ln P = x_i (1 - n_total / q0_i). The common
                # wall occupancy cancels here and multiplies the final loading.
                return [(q0[0] - q0[1]) / (x[0] * q0[1] + x[1] * q0[0])]

            logit_zero = math.log(x_far_zero[0]) - math.log(x_far_zero[1])
            result = solve_ivp(logit_derivative, (math.log(start_p), math.log(pressure)),
                               [logit_zero], method="DOP853", rtol=1e-8, atol=1e-10)
            if not result.success:
                raise RouteDomainError(f"Outer-space composition integration failed: {result.message}")
            final_logit = result.y[0, -1]
            x_far = np.array([expit(final_logit), expit(-final_logit)])
        q0 = far_q0(pressure, x_far, near["x"])
        theta = np.sum(near["n"] / self._near_capacity)
        loading = near["n"] + x_far * (theta / np.sum(x_far / q0))
        return {"n": loading, "P0_near": near["P0"], "P0_far": partial / x_far}

    def predict(self, partial_pressure_bar):
        """Return the two component loadings, in mol/kg and in input order."""
        return self.state(partial_pressure_bar)["n"]

    __call__ = predict
