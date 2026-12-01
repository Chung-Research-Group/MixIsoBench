import numpy as np
import pytest

from mixture_isotherms.lattice.vsm_anrtl import Prediction, UnaryVSM, train


PARAMETERS = ((4.2065, 4214.3, 5042.5, 655.88), (6.5743, 383.7, 4483.3, 679.16))
WINDOWS = ((.005, 1.), (.008, 1.1))


def norit(t, convention):
    gases = [UnaryVSM.from_table(t, *row, sign_convention=convention) for row in PARAMETERS]
    return Prediction("VSM_aNRTL", tuple((g.capacity, g.henry, g.tau_vi) for g in gases), WINDOWS)


@pytest.mark.parametrize("temperature,figure", [
    (303, [.60423, .76420, .85788, .93119]),
    (333, [.59793, .76958, .86591, .93764]),
    (363, [.58720, .76832, .86925, .94111]),
])
def test_norit_propane_ethane_journal_figure_6(temperature, figure):
    y = np.array([.2, .4, .6, .8])
    f = .5 * np.column_stack((y, 1 - y))
    q, outside = norit(temperature, "figure_6").states(f)
    np.testing.assert_allclose(q[:, 0] / q.sum(axis=1), figure, atol=.0016, rtol=0)
    assert not outside.any()
    if temperature == 303:
        q, _ = norit(temperature, "eq_11").states(f)
        np.testing.assert_allclose(q[:, 0] / q.sum(axis=1), [.53300, .69828, .80457, .89670], atol=1e-5)


def test_unary_equation_and_endpoint_continuity():
    for t in (-2.4, 0., 1.6):
        unary = UnaryVSM(4., 1.7, t)
        theta = np.linspace(.0001, .9999, 26)
        g = np.exp(-.3 * t)
        explicit = (g-1) * (g*theta-2*g-theta) * theta*t / (g*(g*theta-g-theta)**2)
        pressure = (4./1.7) * theta/(1-theta) * np.exp(explicit)
        np.testing.assert_allclose(unary.loading(pressure), 4.*theta, rtol=1e-9)
    model = norit(303, "figure_6")
    points = np.array([[.1, .3], [1., 1e-14], [1., 0.], [0., 1.], [0., 0.]])
    q, flags = model.states(points)
    for fs, expected in zip(points, q):
        np.testing.assert_allclose(model(fs)[:2], expected, atol=1e-9)
    assert abs(q[1, 0] - q[2, 0]) < 1e-10
    assert list(flags) == [False, True, False, False, False]


def test_pure_only_fit():
    model = norit(303, "figure_6")
    pressure = np.geomspace(.0001, 10., 30)
    pure = tuple((pressure, model.pure_loading(i, pressure)) for i in range(2))
    fit = train("VSM_aNRTL", pure)
    for i in range(2):
        np.testing.assert_allclose(fit.pure_loading(i, pressure), pure[i][1], atol=1e-7)
    with pytest.raises(ValueError, match="only"):
        train("VSM_aNRTL", pure, calibration=pure)
