import csv
from math import isinf, log

import pytest

from mixture_isotherms.calculators import okazaki


BASE = dict(pure_solvent_g_g=.2, liquid_isotherm_g_g=.1, condensed_volume_cm3_g=.3,
            wet_area_fraction=.5, liquid_solvent_volume_fraction=.25, solvent_density_g_cm3=.8,
            water_density_g_cm3=1., solvent_molar_mass_g_mol=50.)


def test_published_dry_and_fully_wet_limits_and_two_component_balance():
    """Eq. 5 and the saturated-vapour limit explicitly discussed in Sect. 3.3."""
    dry = okazaki.loadings(**dict(BASE, condensed_volume_cm3_g=0, wet_area_fraction=0))
    assert (dry.q_solvent_g_g, dry.q_water_g_g) == (.2, 0)
    saturated = okazaki.loadings(**dict(BASE, wet_area_fraction=1.))
    assert saturated.dry_surface_solvent_g_g == 0
    assert saturated.q_solvent_g_g == pytest.approx(.1 + (.3 - .1/.8)*.8*.25)
    assert saturated.q_water_g_g == pytest.approx((.3 - .1/.8)*.75)
    partial = okazaki.loadings(**BASE)
    assert partial.q_solvent_mol_kg == pytest.approx((.1 + .05 + .0475)*20)
    assert partial.q_water_g_g == pytest.approx(.178125)
    assert ((partial.q_solvent_g_g-partial.dry_surface_solvent_g_g)/.8
            + partial.q_water_g_g/1.) == pytest.approx(.3)


def test_kelvin_and_cumulative_wetted_area():
    args = (303.15, .07, 18., .6)
    radius = okazaki.kelvin_radius_nm(.5, *args)
    assert radius == pytest.approx(2*.07*18e-6*.6/(8.31446261815324*303.15*(-log(.5)))*1e9)
    assert okazaki.kelvin_radius_nm(0., *args) == 0
    assert isinf(okazaki.kelvin_radius_nm(1., *args))
    # The first third of volume in these pore bins carries half the total area.
    assert okazaki.wet_area_fraction([1, 3, 5], [0, 1, 3], 1) == pytest.approx(.5)
    assert okazaki.wet_area_fraction([1, 3, 5], [0, 1, 3], 2) == pytest.approx(.75)
    with pytest.raises(ValueError, match="outside"):
        okazaki.wet_area_fraction([1, 3, 5], [0, 1, 3], 3.1)
    with pytest.raises(ValueError, match="occupies"):
        okazaki.loadings(**dict(BASE, liquid_isotherm_g_g=1.))


def test_pore_branch_from_independent_curves():
    curves = dict(solvent_bar=.01, water_bar=.02, water_sat_bar=.04,
                  water_adsorption=([0., .5, 1.], [0., .1, .4]),
                  water_desorption=([0., .5, 1.], [0., .3, .4]),
                  area_by_volume=([0., .1, .3, .4], [0., .4, .85, 1.]))
    # Assumption 3: an insoluble solvent preserves water hysteresis.
    assert okazaki.condensate_from_curves(soluble=False, branch="adsorption", **curves) == (.1, .4)
    assert okazaki.condensate_from_curves(soluble=False, branch="desorption", **curves) == (.3, .85)
    # Assumption 2: a soluble solvent wets the carbon like the water desorption branch.
    for label in ("adsorption", "desorption"):
        assert okazaki.condensate_from_curves(soluble=True, branch=label, mixture_bubble_bar=.06,
                    water_to_mixture_tension_volume_ratio=1., **curves) == (.3, .85)
    with pytest.raises(ValueError, match="bubble pressure"):
        okazaki.condensate_from_curves(soluble=True, branch="adsorption", **curves)


def test_csv_and_input_fails_before_writing(tmp_path):
    states, out = tmp_path / "states.csv", tmp_path / "output.csv"
    with states.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["state_id", "branch", *BASE])
        writer.writeheader()
        writer.writerow(dict(BASE, state_id="test", branch="adsorption"))
    okazaki.main(["--states", str(states), "--out", str(out)])
    with out.open(newline="") as handle:
        observed = next(csv.DictReader(handle))
    assert float(observed["q_water_g_g"]) == pytest.approx(.178125)
    states.write_text(states.read_text().replace("adsorption", "unspecified"))
    snapshot = out.read_bytes()
    with pytest.raises(ValueError, match="row 2"):
        okazaki.run(states, out)
    assert out.read_bytes() == snapshot
