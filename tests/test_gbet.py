import csv
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from mixture_isotherms.multilayer.gbet import GBETDomainError, predict


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "special" / "gbet_anatase"
MODEL = dict(capacity_phi_mol_kg=1.8, area_ratios=[0.8, 1.3],
             affinity_bar_inv=[2., 3.], tau_phi=[-.7, .4], tau12=1.2)


def test_nonideal_binary_satisfies_original_layer_equations():
    # Solve the four published area balances directly as an independent check.
    p = np.array([.15, .25])
    liquid = np.array([.7, .3])
    r = p.sum() / (1.1 * .8)
    areas = np.array([.8, 1.3, 1.])
    capacity = MODEL["capacity_phi_mol_kg"]
    tau = np.array([[0., 1.2, -.7], [-1.2, 0., .4], [.7, -.4, 0.]])
    G = np.exp(-.3 * tau)

    def balances(log_moles):
        moles = np.exp(log_moles)
        x = moles[:3] / moles[:3].sum()
        w = x * areas
        # Component-wise area-based adsorption NRTL including the vacancy.
        gamma = np.exp([areas[i] * sum(w[j] ** 2 * tau[i, j] * (G[i, j] - 1)
                           / np.dot(w, G[:, j]) ** 2 for j in range(3)) for i in range(3)])
        terms = gamma[-1] * areas[:2] / gamma[:2] * np.array([2., 3.]) * p
        denominator = 1 - r + terms.sum()
        theta = moles[:3] * areas / capacity
        total_area = theta[:2].sum() + moles[-1] * (liquid @ areas[:2]) / capacity
        return np.r_[theta[:2] - terms / denominator, theta[-1] - (1 - r) / denominator,
                     total_area - terms.sum() / ((1 - r) * denominator)]

    independent = least_squares(balances, np.zeros(4), gtol=1e-13, ftol=1e-13, xtol=1e-13)
    np.testing.assert_allclose(independent.fun, 0, atol=1e-10)
    moles = np.exp(independent.x)
    np.testing.assert_allclose(predict(MODEL, p, .8, liquid, 1.1),
                               moles[:2] + moles[-1] * liquid, rtol=1e-9)


def test_equal_sites_pure_endpoint_reduces_to_classical_bet():
    model = dict(MODEL, area_ratios=[1., 1.], tau_phi=[0., 0.], tau12=0.)
    p, saturation, k = .26, .7, model["affinity_bar_inv"][1]
    ratio = p / saturation
    expected = model["capacity_phi_mol_kg"] * k * p / ((1-ratio) * (1-ratio+k*p))
    np.testing.assert_allclose(predict(model, [0., p], saturation, [0., 1.], 1.),
                               [0., expected])
    np.testing.assert_equal(predict(model, [0., 0.], None, None, None), [0., 0.])


@pytest.mark.parametrize("partial,dew,liquid,eta", [
    ([.15, .25], None, None, 1.),
    ([.15, .25], np.inf, [.7, .3], 1.),
    ([.15, .25], .40, [.7, .3], 1.1),
    ([.15, .25], .50, [.7, .3], .75),
    ([.15, .25], .80, [.7, .5], 1.),
    ([.15, 0.], .80, [.7, .3], 1.),
])
def test_invalid_or_absent_dew_state(partial, dew, liquid, eta):
    with pytest.raises(GBETDomainError):
        predict(MODEL, partial, dew, liquid, eta)


def test_published_binary_model_curves_independent_of_unary_area_fit():
    doc = json.loads((EXAMPLE / "parameters.json").read_text())
    isotherm, = doc["isotherms"]
    vle, = isotherm["dew_points"]
    y1 = vle["y1"]
    with (EXAMPLE / "states.csv").open() as f:
        states = {r["state_id"]: float(r["P_bar_abs"]) for r in csv.DictReader(f)}
    with (EXAMPLE / "author_curves.csv").open() as f:
        curves = list(csv.DictReader(f))
    assert len(states) == len(curves) == 3
    for row in curves:
        pressure = states[row["state_id"]]
        result = predict(isotherm["parameters"], pressure * np.array([y1, 1-y1]),
                         vle["dew_pressure_bar"], vle["liquid_mole_fractions"], vle["eta"])
        expected = [float(row["approx_q1_mol_kg"]), float(row["approx_q2_mol_kg"])]
        np.testing.assert_allclose(result, expected, atol=.004, rtol=0)


def test_recover_example_vacancy_area_using_only_the_pure_curves():
    state = json.loads((EXAMPLE / "parameters.json").read_text())["isotherms"][0]
    molecular_areas = np.array([.175, .1627])
    points = []
    for i, name in enumerate(("pure_1.csv", "pure_2.csv")):
        with (EXAMPLE / name).open() as handle:
            for row in csv.DictReader(handle):
                p = float(row["f_bar"])
                if p < .001:
                    points.append((i, p, float(row["q_mol_kg"])))

    def log_residuals(area):
        area_ratios = molecular_areas / area[0]
        parameters = dict(state["parameters"], area_ratios=area_ratios,
                          capacity_phi_mol_kg=.128 * area_ratios[1])
        residuals = []
        for i, pressure, target in points:
            component = np.eye(2)[i]
            q = predict(parameters, pressure * component, (.245, 1.102)[i],
                        component, (1.11, 1.21)[i])
            residuals.append(np.log(q[i] / target))
        return residuals

    assert len(points) == 6
    recovered = least_squares(log_residuals, [.16], bounds=(.08, .30)).x[0]
    np.testing.assert_allclose(molecular_areas / recovered, state["parameters"]["area_ratios"],
                               rtol=2e-5)
