"""Quantitative options used by MixIsoBench with Wilkins' single-temperature family."""
import json

import numpy as np

from ..core._cohort_fit import data_key
from .wilkins_prediction import SelectionPending, fit_pure_terms, pure_loadings


# BET and GAB give the same pressure-dependent functional form at fixed T.
PARAMETERS = {"SSL": 2, "AL": 2, "BET": 3, "DSL": 4, "DSBET": 6}


def assess_pure_inputs(pure, names):
    """Select unary forms by Gaussian AICc on absolute loadings at positive pressure."""
    components = []
    for (f, q), name in zip(data_key(pure), names):
        f, q = np.asarray(f), np.asarray(q)
        n = len(f)
        scores = []
        for form, count in PARAMETERS.items():
            k = count + 1  # Include the common residual variance of this unary fit.
            if n <= k + 1 or len(np.unique(f)) < count:
                continue
            try:
                terms = fit_pure_terms(form, (f, q))
                residual = (pure_loadings(terms, f) - q) / max(q)
            except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError):
                continue
            mse = float(np.mean(np.square(residual)))
            if np.isfinite(mse):
                score = n*np.log(max(mse, 1e-20)) + 2*k + 2*k*(k+1)/(n-k-1)
                scores.append((score, count, form))
        if not scores:
            raise SelectionPending(f"{name}: no supported unary fit with finite AICc. Supply an assessed pure form or additional positive-pressure data.")
        _, _, form = min(scores)
        dual = form in ("DSL", "DSBET")
        components.append({"name": name, "isotherm_type": "I" if form in ("SSL", "DSL") else "II",
                           "fit_stage": "dual_ok" if dual else "single_ok",
                           "single_model": None if dual else form})
    return {"components": components}


def describe_candidates(pending, pressure, y):
    """Report alternative loadings for one state without creating an error rank."""
    fields = {"status": "selection_pending", "detail": str(pending)}
    if not pending.candidates:
        return fields
    f = np.asarray([pressure*y, pressure*(1-y)])
    predictions = {}
    flags = []
    for name, model in pending.candidates.items():
        try:
            q1, q2, outside = model(f)
            predictions[name] = [q1, q2]
            flags.append(outside)
        except (ValueError, RuntimeError, ArithmeticError):
            predictions[name] = None
    fields.update(wilkins_pure_models="/".join(pending.pure_models),
                  wilkins_selection_basis="unresolved",
                  wilkins_candidates=json.dumps(predictions, separators=(",", ":"), allow_nan=False))
    if flags:
        fields["outside_pure_range"] = str(any(flags)).lower()
    if all(pair is not None for pair in predictions.values()):
        for column, values in enumerate(zip(*predictions.values()), start=1):
            fields[f"wilkins_q{column}_min_mol_kg"] = min(values)
            fields[f"wilkins_q{column}_max_mol_kg"] = max(values)
    return fields
