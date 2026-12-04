import math

import numpy as np
import pytest
from scipy.integrate import quad

from mixture_isotherms.core._solution import IASTModel, PureIsotherm
from mixture_isotherms.adsorbed_solution.frey_rodrigues import ExplicitIAS, MONOTONE, PadeIsotherm, fit_pade, train

PRESSURES = np.geomspace(1e-3, 4., 25)
WINDOWS = np.array([[1e-3, 4.], [1e-3, 4.]])
# Constants (a, f, c) of eq 7. Gas 1 has the constants of Figure 1 of the paper.
GASES = (PadeIsotherm(8.0, -0.835, 0.02777), PadeIsotherm(2.0, -0.34, 0.02))
# Table 1 of the paper: P1 = P2 = 1, b1 = b2 = 1, q_m = 4 and 3.
TABLE_LANGMUIR = np.array([[4., 1.], [3., 1.]])


class Clamped:
    """The isotherm of eq 9 with a steep continuation above its limit fugacity.

    The bracket search of the numerical solver also calls the pure-component isotherm above the limit.
    """

    def __init__(self, gas):
        self.gas, self.top = gas, math.log(gas.limit_fugacity) - 1e-9

    def evaluate_log(self, logf):
        if logf < self.top:
            return self.gas.evaluate_log(logf)
        return 1e9, 0., self.gas.limit_potential + 1e9 * (logf - self.top)


def reciprocity(model, f, step=1e-5):
    d12 = (model([f[0], f[1] * math.exp(step)])[0] - model([f[0], f[1] * math.exp(-step)])[0]) / (2 * step)
    d21 = (model([f[0] * math.exp(step), f[1]])[1] - model([f[0] * math.exp(-step), f[1]])[1]) / (2 * step)
    return d12, d21


def test_pure_isotherm_is_eq_9_with_the_reference_pressure_of_eq_7():
    a, f, c = 8.0, -0.835, 0.02777
    gas = GASES[0]
    for p in (1e-3, 0.5, 2.0, 4.0, 9.0):
        root = math.sqrt((f * f - 4. * a * c) * p * p - 2. * f * p + 1.)
        printed = ((1. - f * p) / root - 1.) / (2. * c * p)                      # eq 9
        loading, slope, potential = gas.evaluate_log(math.log(p))
        integral = quad(lambda v: gas.loading(math.exp(v)), -50., math.log(p), epsabs=1e-13, epsrel=1e-12,
                        limit=400)[0]
        step = 1e-6
        difference = (gas.loading(p * math.exp(step)) - gas.loading(p * math.exp(-step))) / (2 * step)
        assert loading == pytest.approx(printed, rel=1e-9)
        assert loading == pytest.approx(gas.loading(p), rel=1e-13)
        assert potential == pytest.approx(integral, rel=1e-9)                    # eq 2
        assert gas.reference_fugacity(potential) == pytest.approx(p, rel=1e-12)  # eq 7
        assert slope == pytest.approx(difference, rel=1e-6)
    assert gas.loading(1e-9) / 1e-9 == pytest.approx(a, rel=1e-6)
    assert gas.limit_fugacity == pytest.approx(1. / (f + 2. * math.sqrt(a * c)))
    with pytest.raises(ValueError, match="limit"):
        gas.loading(gas.limit_fugacity * 1.01)


def test_table_1_and_figure_1_of_the_paper():
    gases = tuple(PadeIsotherm.from_langmuir(*row) for row in TABLE_LANGMUIR)
    model = ExplicitIAS(gases, WINDOWS, TABLE_LANGMUIR)
    q1, q2, _ = model([1., 1.])
    assert (round(q1, 3), round(q2, 3)) == (1.446, 0.901)                       # column "1/2 Pade Approx."
    # Eq 19 of the paper is eq 8 with the constants of eq 18.
    q_m, b = TABLE_LANGMUIR.T
    weight = b * np.ones(2)
    coefficients = [np.sum(weight * np.prod(q_m) / q_m), -6. * (2. + weight.sum()) * np.prod(q_m),
                    12. * np.prod(q_m) * np.sum(b * q_m)]
    assert model.potential([1., 1.])[0] == pytest.approx(min(np.roots(coefficients)), rel=1e-12)
    # The other columns of Table 1: exact IAS and the extended Langmuir equation.
    exact = IASTModel([PureIsotherm("L", row) for row in TABLE_LANGMUIR]).state([1., 1.])["n"]
    assert [round(v, 3) for v in exact] == [1.449, 0.899]
    np.testing.assert_allclose((q1, q2), exact, rtol=4e-3)
    # Figure 1: the Langmuir constants 5.06 and 1.58 give the first estimates of eq 18, close to the fitted
    # constants a = 8.0, f = -0.835 and c = 0.02777 of the caption.
    start = PadeIsotherm.from_langmuir(5.06, 1.58)
    np.testing.assert_allclose((start.henry, start.linear, start.quadratic), (8.0, -0.835, 0.02777), rtol=0.07)


def test_explicit_solution_equals_the_numerical_iast_solver():
    model = ExplicitIAS(GASES, WINDOWS)
    reference = IASTModel([Clamped(gas) for gas in GASES])
    for state in ([0.6, 0.3], [0.3, 0.9], [0.01, 1.2], [2.5, 0.02], [1e-5, 1e-5]):
        solved = reference.state(state)
        q1, q2, _ = model(state)
        np.testing.assert_allclose((q1, q2), solved["n"], rtol=1e-8)
        assert model.potential(state)[0] == pytest.approx(solved["psi"], rel=1e-8)


def test_gibbs_adsorption_reciprocity():
    d12, d21 = reciprocity(ExplicitIAS(GASES, WINDOWS), [0.6, 0.3])
    assert d12 == pytest.approx(d21, rel=1e-6)
    assert d12 < 0
    # The Langmuir route of Table 1 mixes the Pade reference pressure with the Langmuir loading.
    # It is not an exact differential. The difference is about two percent at the state of Table 1.
    gases = tuple(PadeIsotherm.from_langmuir(*row) for row in TABLE_LANGMUIR)
    d12, d21 = reciprocity(ExplicitIAS(gases, WINDOWS, TABLE_LANGMUIR), [1., 1.])
    assert d12 == pytest.approx(d21, rel=0.05)
    assert d12 != pytest.approx(d21, rel=1e-3)


@pytest.mark.parametrize("langmuir", [None, TABLE_LANGMUIR])
def test_limits(langmuir):
    gases = GASES if langmuir is None else tuple(PadeIsotherm.from_langmuir(*row) for row in langmuir)
    model = ExplicitIAS(gases, WINDOWS, langmuir)

    def pure_loading(i, p):
        if langmuir is None:
            return gases[i].loading(p)
        return langmuir[i, 0] * langmuir[i, 1] * p / (1. + langmuir[i, 1] * p)

    assert model([0., 0.]) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = 0.8
        out = model(f)
        assert out[i] == pytest.approx(pure_loading(i, 0.8), rel=1e-12)
        assert out[1 - i] == 0. and not out[2]
        f[1 - i] = 1e-13
        assert model(f)[i] == pytest.approx(out[i], rel=1e-9)
    # Henry limit.
    henry = np.array([gas.henry for gas in gases])
    np.testing.assert_allclose(model([2e-8, 3e-8])[:2], henry * [2e-8, 3e-8], rtol=1e-6)
    # Two identical gases share the pure-component loading at the total fugacity.
    twin = ExplicitIAS((gases[0], gases[0]), WINDOWS, None if langmuir is None else langmuir[[0, 0]])
    np.testing.assert_allclose(twin([0.3, 0.9])[:2], np.array([0.25, 0.75]) * pure_loading(0, 1.2), rtol=1e-12)
    # Component order.
    swapped = ExplicitIAS(gases[::-1], WINDOWS[::-1], None if langmuir is None else langmuir[::-1])
    np.testing.assert_allclose(swapped([0.9, 0.3])[:2][::-1], model([0.3, 0.9])[:2], rtol=1e-12)
    # The flag reports a pure reference fugacity outside the fitted range.
    narrow = ExplicitIAS(gases, np.array([[1e-3, 1.], [1e-3, 1.]]), langmuir)
    assert narrow([0.9, 0.9])[2] and not narrow([0.1, 0.1])[2]


def test_state_above_the_limit_of_the_pade_form_is_rejected():
    model = ExplicitIAS(GASES, WINDOWS)
    with pytest.raises(ValueError, match="no real spreading pressure"):
        model([9.5, 0.])
    # Gas 2 has the smaller limit of the spreading pressure, sqrt(a / c).
    assert GASES[1].limit_potential < GASES[0].evaluate_log(math.log(6.))[2]
    with pytest.raises(ValueError, match="pure-component isotherm of gas 2"):
        model([6., 0.01])
    with pytest.raises(ValueError, match="nonnegative"):
        model([0.2, -0.1])


def test_fit_recovers_parameters_and_training_reproduces_the_mixture():
    for gas in GASES:
        fitted = fit_pade(PRESSURES, gas.loading(PRESSURES))
        np.testing.assert_allclose((fitted.henry, fitted.linear, fitted.quadratic),
                                   (gas.henry, gas.linear, gas.quadratic), rtol=1e-6)
    trained = train("IAST_explicit_FR", [(PRESSURES, gas.loading(PRESSURES)) for gas in GASES])
    np.testing.assert_allclose(trained([0.6, 0.3])[:2], ExplicitIAS(GASES, WINDOWS)([0.6, 0.3])[:2], rtol=1e-6)
    # A Langmuir isotherm below a coverage of about 0.85 is close to an isotherm of eq 9.
    pressure = np.geomspace(1e-3, 5., 30)
    langmuir = 3. * pressure / (1. + pressure)
    fitted = fit_pade(pressure, langmuir)
    assert np.max(np.abs(fitted.loading(pressure) - langmuir)) < 0.01
    assert fitted.linear / math.sqrt(fitted.henry * fitted.quadratic) > MONOTONE


def test_langmuir_route_trains_on_langmuir_data():
    pressure = np.geomspace(1e-3, 6., 30)
    pure = [(pressure, q_m * b * pressure / (1. + b * pressure)) for q_m, b in TABLE_LANGMUIR]
    trained = train("IAST_L_Pade_FR", pure)
    np.testing.assert_allclose(trained.langmuir, TABLE_LANGMUIR, rtol=1e-6)
    q1, q2, outside = trained([1., 1.])
    assert (round(q1, 3), round(q2, 3)) == (1.446, 0.901) and not outside


def test_rejects_bad_input():
    with pytest.raises(ValueError, match="Four distinct"):
        fit_pade([1., 2., 3.], [.3, .5, .6])
    with pytest.raises(ValueError, match="Four distinct"):
        train("IAST_L_Pade_FR", [(np.array([1., 2., 3.]), np.array([.3, .5, .6]))] * 2)
    with pytest.raises(ValueError, match="zero loading at zero fugacity"):
        fit_pade([0., 1., 2., 3., 4.], [.1, .3, .5, .6, .7])
    with pytest.raises(ValueError, match="a > 0 and c > 0"):
        PadeIsotherm(1., -0.1, 0.)
    with pytest.raises(ValueError, match="does not increase"):
        PadeIsotherm(1., -1.95, 1.)
    with pytest.raises(ValueError, match="Unknown"):
        train("IAST_explicit", [])
    with pytest.raises(ValueError, match="Two pure-component isotherms"):
        train("IAST_explicit_FR", [(PRESSURES, GASES[0].loading(PRESSURES))])
