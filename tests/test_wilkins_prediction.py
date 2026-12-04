"""Wilkins SI selections and numerical binary predictions at fixed temperature."""

import csv
from pathlib import Path

import numpy as np
import pytest

from mixture_isotherms.multilayer.wilkins_prediction import SelectionPending, fit_pure_terms, pure_loadings, train


WF = "Wilkins_selected"
F200 = Path(__file__).resolve().parents[1] / "examples" / "special" / "wilkins_f200"


def tables(name):
    with (F200 / name).open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def f200_data():
    curves = []
    for gas in ("CO2", "H2O"):
        rows = tables(f"pure_{gas}.csv")
        curves.append(([float(r["f_bar"]) for r in rows], [float(r["q_mol_kg"]) for r in rows]))
    coords = {}
    for row in tables("states.csv"):
        p, y = float(row["P_bar_abs"]), float(row["y1"])
        coords[row["state_id"]] = (y*p, (1-y)*p)
    return curves, coords


DSL = {"name": "CO2", "isotherm_type": "I", "fit_stage": "dual_ok"}
BET = {"name": "H2O", "isotherm_type": "II", "fit_stage": "single_ok", "single_model": "BET"}


def choices(*components, **extra):
    return {"components": list(components), **extra}


def test_f200_published_parameter_predictions():
    # Independent calculation of Eqs. 39–40 and Table 7 single-site placement.
    # Both unary curves are samples of published fits; no experimental validation implied.
    curves, coords = f200_data()
    expected = tables("published_parameter_predictions.csv")
    for pairing in ("PP", "PN", "EES"):
        options = dict(accepted_pairing=pairing, evidence="expected")
        model = train(WF, curves, model_inputs=choices(DSL, BET, **options))
        reverse = train(WF, curves[::-1], model_inputs=choices(BET, DSL, **options))
        assert model.pure_models == ("DSL", "BET")
        assert model.pairing == pairing and model.selection_basis == "accepted_expected"
        for row in expected:
            if row["pairing"] != pairing:
                continue
            f = coords[row["state_id"]]
            q = [float(row["q_CO2_mol_kg"]), float(row["q_H2O_mol_kg"])]
            np.testing.assert_allclose(model(f)[:2], q, rtol=1e-5, atol=1e-7)
            np.testing.assert_allclose(reverse(f[::-1])[:2], q[::-1], rtol=1e-5, atol=1e-7)
        for i, (p, q) in enumerate(curves):
            f = [0., 0.]
            f[i] = p[len(p)//2]
            np.testing.assert_allclose(model(f)[i], q[len(p)//2], rtol=1e-6)
            assert model(f)[1-i] == 0


def test_calibration_predicts_on_independent_states_and_trial_is_provisional():
    curves, coords = f200_data()
    options = choices(DSL, BET)
    with pytest.raises(SelectionPending, match="PP, PN, EES") as pending:
        train(WF, curves, model_inputs=options)
    assert set(pending.value.candidates) == {"PP", "PN", "EES"}
    assert pending.value.pure_models == ("DSL", "BET")
    assert all(m.selection_basis == "unresolved" for m in pending.value.candidates.values())
    expected = {row["state_id"]: [float(row["q_CO2_mol_kg"]), float(row["q_H2O_mol_kg"])]
                for row in tables("published_parameter_predictions.csv") if row["pairing"] == "PN"}
    seed = next(iter(coords))
    observed = ([coords[seed]], [expected[seed]])
    model = train(WF, curves, calibration=observed, model_inputs=options)
    assert model.pairing == "PN" and model.selection_basis == "binary_calibration"
    for key in coords.keys() - {seed}:
        np.testing.assert_allclose(model(coords[key])[:2], expected[key], rtol=1e-5, atol=1e-7)
    trial = train(WF, curves, model_inputs=dict(options, evidence="expected", coadsorption="nonideal"))
    assert trial.pairing == "EES" and trial.selection_basis == "trial_expected"
    # An explicit choice does not consult the calibration table.
    fixed = train(WF, curves, calibration=observed,
                  model_inputs=dict(options, evidence="observed", accepted_pairing="PP"))
    assert fixed.pairing == "PP" and fixed.selection_basis == "accepted_observed"
    with pytest.raises(ValueError, match="diverge"):
        trial([.2, 1e4])
    with pytest.raises(ValueError, match="calibration"):
        train(WF, curves, calibration=([[.25, .001]], [[0., np.nan]]), model_inputs=options)


def test_single_site_al_and_gab_specializations():
    p = np.geomspace(.01, 2., 16)
    alpha = .3
    al = choices({"name": "A", "isotherm_type": "III", "fit_stage": "single_ok", "single_model": "AL"},
                 {"name": "B", "isotherm_type": "I", "fit_stage": "single_ok"})
    curves = [(p, 2*alpha*p / (1-alpha*p)), (p, 3*.8*p/(1+.8*p))]
    fit = train(WF, curves, model_inputs=al)
    assert fit.pairing == "single-site" and fit.selection_basis == "pure_fits"
    np.testing.assert_allclose(fit([.4, .7])[:2], [2*.3*.4/(1-.3*.4), 3*.8*.7/(1+.8*.7)], rtol=1e-6)
    # GAB and BET differ in parameter notation; their fitted isotherms coincide.
    bet = {"name": "A", "isotherm_type": "II", "fit_stage": "single_ok", "single_model": "BET"}
    gas_b = al["components"][1]
    curves[0] = (p, 2*1.8*p/((1-.1*p)*(1+1.7*p)))
    fitted = fit_pure_terms("BET", curves[0])
    np.testing.assert_allclose(pure_loadings(fitted, p), curves[0][1], rtol=2e-7)
    with pytest.raises(ValueError, match="diverge"):
        pure_loadings(fitted, [101.])
    m_bet = train(WF, curves, model_inputs=choices(bet, gas_b))
    m_gab = train(WF, curves, model_inputs=choices(dict(bet, single_model="GAB"), gas_b))
    np.testing.assert_allclose(m_bet([.45, .7]), m_gab([.45, .7]))
    with pytest.raises(SelectionPending):
        train(WF, curves, model_inputs=choices(dict(bet, fit_stage="dual_failed"), gas_b))
    with pytest.raises(SelectionPending):
        train(WF, curves)


def test_two_genuine_dsbet_curves_and_independent_binary_equation():
    p = np.geomspace(.002, 3., 60)
    a = np.array([[1.6, 7., .08], [4.4, .3, .23]])
    b = np.array([[1.5, 3., .05], [3.8, .4, .2]])
    curves = [(p, pure_loadings(rows, p)) for rows in (a, b)]
    component = {"name": "A", "isotherm_type": "II", "fit_stage": "dual_ok"}
    f = np.array([.25, 1.2])
    for pairing in ("PP", "PN"):
        model = train(WF, curves, model_inputs=choices(component, dict(component, name="B"),
                                                      accepted_pairing=pairing, evidence="expected"))
        q = np.zeros(2)
        for a_site, b_site in zip(a, b if pairing == "PP" else b[::-1]):
            Q, S, L = np.column_stack((a_site, b_site))
            denominator = (1-L@f)*(1+(S-L)@f)
            numerator = S + (L*S[::-1] - L[::-1]*S)*f[::-1]
            q += Q * f * numerator / denominator
        np.testing.assert_allclose(model(f)[:2], q, rtol=3e-7)


def test_two_dual_site_prediction_and_indistinguishable_calibration():
    p = np.geomspace(.001, 10., 32)
    curve = (p, 2.0*8*p/(1+8*p) + 4*.45*p/(1+.45*p))
    components = (DSL, dict(DSL, name="N2"))
    pp = train(WF, [curve, curve], model_inputs=choices(*components, evidence="observed", accepted_pairing="PP"))
    f = np.array([.4, .6])
    pure = 2.*8./9. + 4.*.45/1.45
    np.testing.assert_allclose(pp(f)[:2], pure*f, rtol=1e-6)
    assert not pp(f)[2] and pp([.0001, .1])[2]
    with pytest.raises(ValueError, match="only PP, PN"):
        train(WF, [curve, curve], model_inputs=choices(*components, evidence="observed", accepted_pairing="EES"))
    # With one symmetric equimolar state and identical gases, PP and PN give
    # different totals but each predicts equal component loadings. A midpoint
    # of their predictions gives precisely the same MAE.
    pn = train(WF, [curve, curve], model_inputs=choices(*components, evidence="observed", accepted_pairing="PN"))
    f = [.5, .5]
    midpoint = (np.asarray(pp(f)[:2]) + np.asarray(pn(f)[:2]))/2
    with pytest.raises(SelectionPending, match="tied") as pending:
        train(WF, [curve, curve], calibration=([f], [midpoint]), model_inputs=choices(*components))
    assert set(pending.value.candidates) == {"PP", "PN"}
