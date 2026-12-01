import math

import pytest
from scipy.constants import R
from scipy.integrate import quad

from mixture_isotherms.calculators.ofast import LangmuirPhase, equilibrium


def test_single_phase_potential_matches_integral_of_total_loading():
    # Dissimilar unary capacities require the actual binary IAST solution.
    phase = LangmuirPhase("lp", 0., 0., (10.1, 8.), (2.2, .5))
    pressure, y = 4., .3

    def total_over_pressure(p):
        states, _ = equilibrium([phase], 304., p, y)
        return sum(states[0].loadings_per_cell) / p

    states, stable = equilibrium([phase], 304., pressure, y)
    assert stable == ("lp",)
    assert states[0].osmotic_kJ_mol_cell == pytest.approx(-R * .304 * quad(total_over_pressure, 0, pressure)[0])
    pure, _ = equilibrium([phase], 304., pressure, 1.)
    assert pure[0].osmotic_kJ_mol_cell == pytest.approx(-R * .304 * 10.1 * math.log1p(pressure * 2.2 / 10.1))


def test_coexistence_zero_pressure_and_mechanical_work():
    closed = LangmuirPhase("closed", 0., 0., (0, 0), (0, 0))
    open_ = LangmuirPhase("open", 0., 15., (2., 0.), (2., 0.))
    states, stable = equilibrium([closed, open_], 300., 0., 0.4)
    assert set(stable) == {"closed", "open"} and all(s.loadings_per_cell == (0., 0.) for s in states)
    states, stable = equilibrium([closed, open_], 300., 1., 0.)
    assert stable == ("closed",)
    assert states[1].osmotic_kJ_mol_cell == pytest.approx(15 * 6.02214076e-5)
    states, stable = equilibrium([closed, open_], 300., 1., 1.)
    assert stable == ("open",) and states[1].loadings_per_cell == pytest.approx((1., 0.))


def test_mil53_phase_island_at_304_k():
    # Fig. 1 of Coudert et al. (2009), with Table 1S inputs. Check well
    # inside the published phase fields for both volume assumptions.
    for delta_volume in (0., -504.):
        phases = (LangmuirPhase("lp", 0., 0., (10.1, 8.), (2.2, .5)),
                  LangmuirPhase("np", 2.5, delta_volume, (2.7, 2.1), (11., .5)))
        for p, y, name in ((.05, 1., "lp"), (2., 1., "np"), (12., 1., "lp"),
                           (3., .05, "lp"), (3., .5, "np"), (12., .5, "lp")):
            assert equilibrium(phases, 304., p, y)[1] == (name,)


def test_inputs():
    for bad_capacity, bad_slope in ((0., 1.), (2., 0.), (-1., 2.), (math.inf, 1.)):
        with pytest.raises(ValueError):
            LangmuirPhase("test", 0., 0., (bad_capacity, 1.), (bad_slope, 1.))
    phase = LangmuirPhase("closed", 0., 0., (0., 0.), (0., 0.))
    with pytest.raises(ValueError):
        equilibrium([phase, phase], 304., 1., .5)
    with pytest.raises(ValueError):
        equilibrium([phase], 304., 1., math.nan)
