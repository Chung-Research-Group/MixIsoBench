import numpy as np
import pytest

from mixture_isotherms.core.models import FittedPure, predict
from mixture_isotherms.adsorbed_solution.yancey_spd import SingleIsobarSPD, train


def published_model():
    # Tables S5 and S7 of doi:10.1021/acs.langmuir.2c01491.s001.
    # Fitted b values are in MPa^-1: divide by 10 for bar^-1.
    fits = (FittedPure("dsl", (.751, .0597, 2.70, 91.8), .01, 10.),
            FittedPure("dsl", (1.24, .569, 4.39, 105.5), .01, 10.))
    return SingleIsobarSPD(fits, 1., (2.05, .205, .746, 2.05))


def test_published_composition_and_selectivity():
    # Rounded SI Table S8. Nine rows agree within 0.04 selectivity units;
    # at y=.75 the source gives 10.46 while its reported parameters give
    # 10.7633. Keep this discrepancy visible and do not fit the test data.
    model = published_model()
    ref = {0.05: 8.52, .15: 9.21, .25: 9.69, .35: 10.15, .45: 10.51,
           .50: 10.64, .60: 10.86, .85: 10.21, .95: 9.01}
    for y1, target in ref.items():
        x1, x2, _ = model.composition([y1, 1-y1])
        assert x1+x2 == pytest.approx(1.0)
        assert (x2/x1)*y1/(1-y1) == pytest.approx(target, abs=.04)
    x1, x2, _ = model.composition([.75, .25])
    assert x1 == pytest.approx(.21797084, abs=1e-8)
    assert .30 < (x2/x1)*3-10.46 < .31


def test_limits_and_component_order():
    m = published_model()
    assert m.composition((1., 0.)) == (1., 0., False)
    assert m.composition((0., 1.)) == (0., 1., False)
    assert m.composition((.05, .95))[2]  # pure HFC-125 reference above 10 bar
    with pytest.raises(ValueError, match="isobar"):
        m.composition((0., 0.))
    with pytest.raises(ValueError, match="isobar"):
        m.composition((.5, 1.))
    ideal = SingleIsobarSPD(m.fits, 1., (1.2, .9, 1., 1.))
    reversed_ = SingleIsobarSPD(m.fits[::-1], 1., (.205, 2.05, 2.05, .746))
    for y in (.001, .5, .98):
        f = (y, 1-y)
        a, b, outside = predict("iast", m.fits, f)
        np.testing.assert_allclose(ideal.composition(f), [a/(a+b), b/(a+b), outside])
        x1, x2, outside = reversed_.composition(f[::-1])
        np.testing.assert_allclose(m.composition(f), [x2, x1, outside])


def test_calibration_on_synthetic_compositions():
    m = published_model()
    p = np.geomspace(.002, 35, 18)
    pure = tuple((p, fit.loading(p)) for fit in m.fits)
    y = np.array([.06, .18, .30, .42, .59, .68, .78, .89, .96])
    f = np.column_stack((y, 1-y))
    # Any positive total per row gives the same observed adsorbed fractions.
    q = np.array([m.composition(row)[:2] for row in f])*np.linspace(1.,4.,len(f))[:,None]
    fitted = train(pure, (f, q))
    for test_y in (.11, .5, .88):
        state = (test_y, 1-test_y)
        np.testing.assert_allclose(fitted.composition(state)[:2], m.composition(state)[:2], atol=2e-5)
    with pytest.raises(ValueError, match="four distinct"):
        train(pure, (f[:3], q[:3]))
    with pytest.raises(ValueError, match="one positive isobar"):
        train(pure, (f * np.arange(1, len(f)+1)[:, None], q))
