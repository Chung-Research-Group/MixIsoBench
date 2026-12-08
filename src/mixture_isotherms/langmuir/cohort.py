"""Pure-data fitting and prediction for the binary occupancy and site models."""

from dataclasses import dataclass
import numpy as np

from ..core._cohort_equations import evaluate
from ..core._cohort_fit import data_key, parameters


IDS = frozenset({
    "EL_free", "EL_common", "LRC_free", "LRC_consistent",
    "Toth_common_exponent_free_q", "Toth_consistent",
    "BET_free", "BET_common", "DSL_common_aligned", "DSL_common_crossed",
    "DSL_common_EES", "DBET_free_aligned", "DBET_free_crossed",
    "DBET_common_aligned", "DBET_common_crossed", "DBET_common_EES",
    "dsEL_P1", "dsEL_P2", "dsEL_arithmetic", "dsEL_geometric", "LV2",
    "multisite_Langmuir", "IAST_S", "SIAST_DSL_aligned", "SIAST_DSL_crossed",
    "SEI_DSL_aligned", "SEI_DSL_crossed",
    "DSL_sequential_EES", "DSL_sequential_PP", "DSL_sequential_PN",
})

# The extended BET workflows. Each can hold its multilayer constant at a known saturation fugacity of a gas.
SATURATION_IDS = frozenset(k for k in IDS if k.startswith(("BET_", "DBET_")))


@dataclass(frozen=True)
class TrainedModel:
    workflow: str
    parameters: np.ndarray
    windows: np.ndarray

    def __call__(self, partial_f_bar):
        f = np.asarray(partial_f_bar, dtype=float)
        if f.shape != (2,) or not np.isfinite(f).all() or np.any(f < 0):
            raise ValueError("provide two finite nonnegative component fugacities in bar")
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            q, outside = evaluate(self.workflow, self.parameters, f, self.windows)
        if not np.isfinite(q).all() or np.any(q < 0):
            raise ValueError(f"{self.workflow} gives a nonfinite or negative loading at this state")
        return float(q[0]), float(q[1]), bool(outside)


def train(workflow, pure, calibration=None, saturation_fugacity=None):
    """Fit both unary isotherms at one temperature and return a callable.

    Each unary observation is (fugacity_bar, absolute_loading_mol_kg).
    No binary calibration is used by this group of workflows.

    saturation_fugacity: for the workflows in SATURATION_IDS, a pair (gas 1, gas 2) of saturation fugacities
    in bar at this temperature, with None for a gas whose multilayer constant is fitted. Each given value holds
    the multilayer constant of that gas at 1/f_sat, so its BET terms diverge at the saturation fugacity. A
    given value must exceed the largest pure-component fugacity of the gas. Other workflows do not accept it.
    """
    if workflow not in IDS:
        raise ValueError(f"unknown occupancy or site workflow {workflow!r}")
    saturation = None
    if saturation_fugacity is not None:
        if workflow not in SATURATION_IDS:
            raise ValueError(f"{workflow} has no multilayer term; a saturation fugacity applies only to "
                             f"{', '.join(sorted(SATURATION_IDS))}")
        if len(saturation_fugacity) != 2:
            raise ValueError("give a saturation fugacity or None for each of the two gases")
        saturation = tuple(None if v is None else float(v) for v in saturation_fugacity)
        if saturation == (None, None):
            saturation = None
    key = data_key(pure)
    pars = np.array(parameters(workflow, key, saturation), copy=True)
    windows = np.asarray([(f[0], f[-1]) for f, q in key], dtype=float)
    pars.setflags(write=False)
    windows.setflags(write=False)
    return TrainedModel(workflow, pars, windows)
