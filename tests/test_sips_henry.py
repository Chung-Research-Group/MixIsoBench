import numpy as np
import pytest

from mixture_isotherms.langmuir.sips_henry import train


PRESSURES = np.geomspace(.002, 25., 30)
PARAMETERS = [(2.5, 1.3, .8, .12), (3.2, .7, 1.5, .04)]


def unary(f, par):
    q, b, s, k = par
    z = (b*f)**s
    return q*z/(1+z) + k*f


def pair():
    return [(PRESSURES, unary(PRESSURES, p)) for p in PARAMETERS]


def test_held_out_binary_reproduces_dry_sips_plus_linear():
    model = train("SipsHenry_dry", pair())
    f = np.array([.8, 2.1])
    c, b, s, k = np.array(PARAMETERS).T
    w = (b*f)**s
    expect = c*w/(1+w.sum()) + k*f
    np.testing.assert_allclose(model(f)[:2], expect, rtol=1e-6)
    assert not model(f)[2]
    assert model([.8, 100.])[2]


def test_pure_limits_zero_pressure_and_component_order():
    model = train("SipsHenry_dry", pair())
    assert model((0., 0.)) == (0., 0., False)
    for i in range(2):
        f = np.zeros(2)
        f[i] = .8
        out = model(f)
        assert out[i] == pytest.approx(unary(.8, PARAMETERS[i]), rel=1e-6)
        assert out[1-i] == 0.
    np.testing.assert_allclose(train("SipsHenry_dry", pair()[::-1])((.4,.8))[:2][::-1], model((.8,.4))[:2])


def test_rejects_insufficient_and_linear_data():
    with pytest.raises(ValueError, match="four distinct"):
        train("SipsHenry_dry", [(np.array([1., 2., 3.]), np.array([.3, .5, .7])), pair()[1]])
    with pytest.raises(ValueError, match="does not identify"):
        train("SipsHenry_dry", [(PRESSURES, 2*PRESSURES), pair()[1]])
    with pytest.raises(ValueError, match="nonnegative"):
        train("SipsHenry_dry", pair())([.2, -.1])


def test_calf20_co2_pure_limit_against_separate_particle_measurements():
    # Dilipkumar et al., 10.1021/acs.langmuir.5c00292: open CO2 circles
    # in SI Fig. S6d. Axes span 0–1 bar and 0–3.5 mmol/g crystal.
    xy = np.array([(80, 261), (86, 211), (91, 176), (98, 142), (115, 110),
                   (136, 89), (169, 70), (190, 64), (210, 54), (236, 49),
                   (263, 41), (287, 35), (312, 31), (337, 27), (360, 22),
                   (372, 20)])
    pressure = (xy[:, 0] - 77.) / 302.5
    per_particle = (287. - xy[:, 1]) * 3.5 / 275. * .946
    model = train("SipsHenry_dry", [(pressure, per_particle), pair()[1]])
    # SI Table S1, independent particle runs in inert He at 39.62–40.1 °C.
    check_pressures = [.4512, .42836, .9088, .87012]
    computed = [model((f, 0.))[0] for f in check_pressures]
    np.testing.assert_allclose(computed, [2.793, 2.769, 3.178, 3.149], rtol=0, atol=.003)
    np.testing.assert_allclose(computed, [2.79, 2.87, 3.15, 3.25], rtol=0, atol=.12)
