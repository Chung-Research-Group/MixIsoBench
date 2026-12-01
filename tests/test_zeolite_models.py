import numpy as np
import pytest

from mixture_isotherms.lattice.zeolite_models import NittaSurface, RuthvenCage, train


def at(geometry, k, f):
    with np.errstate(divide="ignore"):
        return geometry.loadings(np.log(k) + np.log(f))


def test_nitta_published_mixture_figs_5_6():
    temperature = 273.15 + (-200-32)*5/9
    # Tables 1 and 2 (O2, N2, CO with affinity in kPa^-1); solid model curves
    # in Figs. 5/6 at gas mole fraction 0.50, 760 mmHg. Graph precision ~0.01.
    rows = [
        (8.10, .22, [1.106, 1.455, 1.364], [0., 584.7, 893.2],
         [.0219, .0538, .184], [.29, .12, .86]),
        (7.84, .33, [1.375, 1.624, 1.564], [0., 326.5, 500.],
         [.108, .412, 2.26], [.20, .05, .91])]
    for sites, frac, n, e, k, expected in rows:
        for (a,b), fraction in zip(((0,1),(0,2),(2,1)), expected):
            g = NittaSurface(sites, [1-frac, frac], np.diag([n[a],n[b]]),
                             [[0.,0.],[e[a],e[b]]], temperature)
            q = at(g, 100*np.array([k[a],k[b]]), np.full(2, 1.01325/2))
            assert q[0]/q.sum() == pytest.approx(fraction, abs=.012)


def test_nitta_sparnaay_limit_and_shared_groups():
    # n_A=n_B=1 recovers a weighted sum of local competitive Langmuir sites.
    t, frac = 300., np.array([.6,.4])
    ratios = np.array([[1.,1.],[5.,.5]])
    f, k = np.array([.4,2.]), np.array([1.1,2.1])
    g = NittaSurface(3., frac, np.eye(2), np.log(ratios)*t, t)
    ads = f*k*ratios
    expected = 3 * frac @ (ads / (1+ads.sum(axis=1))[:,None])
    np.testing.assert_allclose(at(g,k,f),expected,rtol=3e-8)
    # Splitting a group into two chemically identical groups changes no loading.
    g = NittaSurface(3., frac, [[.5,.5,0.],[0.,0.,1.]],
                     np.log(ratios[:,[0,0,1]])*t,t)
    np.testing.assert_allclose(at(g,k,f),expected,rtol=3e-8)


def test_ruthven_original_5a_isotherm():
    # Ruthven (1984), Table 4.1 reproducing the 1976 paper: at 145 K, CO/N2.
    # Fig. 4.17a at y_CO=0.5: solid line near x_CO=0.92, total ~10.9/cage.
    cage = RuthvenCage(.45, [1/13,1/13.5])
    q = at(cage, np.array([50.,3.7])*760/1.01325, np.full(2,1.01325/2))
    assert q[0]/sum(q) == pytest.approx(.92, abs=.01)
    assert q.sum()/.45 == pytest.approx(10.9, abs=.12)


def test_cage_equal_sizes_and_single_occupancy():
    f, k = np.array([.6,1.8]), np.array([1.2,.3])
    activity = f*k
    cage = RuthvenCage(2., [.2,.2])
    q = at(cage,k,f)
    assert q[0]/q[1] == pytest.approx(activity[0]/activity[1], rel=1e-12)
    np.testing.assert_allclose(q.sum(), at(cage, [1.,1.], [activity.sum(),0.])[0])
    cage = RuthvenCage(2., [.65,.58])
    np.testing.assert_allclose(at(cage,k,f),2.*activity/(1+sum(activity)))


def test_zeolite_dilute_and_saturation_limits():
    temp = 144.261111
    fractions = [.777, .223]
    n = [1.36, 1.62]
    offsets = np.array([[0.,0.],[738.,215.]])
    g = NittaSurface(3., fractions, np.diag(n), offsets, temp)
    f = np.array([1e-16,2e-16])
    henry = 3*(fractions @ np.exp(offsets/temp))**n
    np.testing.assert_allclose(at(g,[1.,1.],f)/f, henry, rtol=1e-10)
    for i in range(2):
        for vacancy in (1e-3, 1e-6, 1e-9):
            log_a = np.full(2, -np.inf)
            log_a[i] = g.inverse_pure(i, (1-vacancy)*g.saturation[i])
            residual = 1 - g.loadings(log_a)[i]/g.saturation[i]
            assert residual == pytest.approx(vacancy, rel=1e-5)

    cage = RuthvenCage(.45, [1/49, .72])
    # 49 molecules would consume the full volume; its Boltzmann weight is zero.
    assert cage.saturation[0] == pytest.approx(48*.45)
    np.testing.assert_allclose(at(cage, [1.,1.], f)/f, [.45,.45], rtol=1e-12)
    assert cage.loadings(np.array([740.,-np.inf]))[0] == pytest.approx(cage.saturation[0])


@pytest.mark.parametrize("wf,inputs,cls", [
    ("Nitta_heterogeneous", {"site_capacity_mol_kg":3.2,"site_fractions":[.7,.3],
     "occupancies":[[1.3,0.],[.1,1.5]],"energy_offsets_K":[[0.,0.],[185.,320.]],
     "temperature_K":300.}, NittaSurface),
    ("Ruthven_cage", {"cage_density_mol_kg":.45,"molecular_volume_fractions":[.12,.18]}, RuthvenCage)])
def test_refit_unary_affinities_and_flag(wf, inputs, cls):
    g = cls(**inputs)
    f = np.geomspace(.025,2.5,8)
    k = [1.6, 2.9]
    pure = [(f,np.array([at(g,k,np.eye(2)[i]*item)[i] for item in f])) for i in range(2)]
    model = train(wf,pure,model_inputs=inputs)
    np.testing.assert_allclose(model([.7,.4])[:2],at(g,k,[.7,.4]),rtol=1e-8)
    assert model([.7,.4])[2] is False
    assert model([0.,4.])[2] is True
    assert model([0.,0.]) == (0.,0.,False)
    with pytest.raises(ValueError):
        model([np.nan,1.])
    with pytest.raises(ValueError,match="structural capacity"):
        train(wf,[(f,np.full_like(f,g.saturation[0]+.1)),pure[1]],model_inputs=inputs)


def test_invalid_structural_inputs():
    with pytest.raises(ValueError,match="reference row"):
        NittaSurface(1, [1], [[1],[1]], [[100]], 300)
    with pytest.raises(ValueError,match="sum to one"):
        NittaSurface(1, [.7,.4], [[1],[1]], [[0],[200]], 300)
    with pytest.raises(ValueError,match="count grid"):
        RuthvenCage(1, [1e-10, .02])
    with pytest.raises(ValueError,match="ratios"):
        RuthvenCage(1, [1., .2])
