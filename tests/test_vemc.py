import numpy as np
import pytest

from mixture_isotherms.core._solution import PureIsotherm
from mixture_isotherms.adsorbed_solution.vemc import VEMC, fit_model, train


def test_exact_langmuir_inverse_and_forward_with_cross_virials():
    # Independent inverse via equal-capacity competitive Langmuir plus the
    # explicit excess chemical potentials, no IAST solver in the reference.
    pure = [PureIsotherm("T", [4, 2, 1]), PureIsotherm("T", [4, .7, 1])]
    model = VEMC(pure, [.13, -.014, .02])
    qs = [[.2, .7], [.9, .2], [.4, .4], [1.1, .8]]
    fs = []
    for a, b in qs:
        vacancy = 4-a-b
        f1 = a/(2*vacancy)*np.exp(.26*b-.042*a*b+.03*b*b)
        f2 = b/(.7*vacancy)*np.exp(.26*a+.06*a*b-.021*a*a)
        fs.append([f1, f2])
        np.testing.assert_allclose(np.exp(model.inverse_log([a,b])), fs[-1], rtol=2e-11)
        np.testing.assert_allclose(model.state(fs[-1])["n"], [a,b], rtol=2e-10)
    fitted = fit_model(pure, (fs[:3], qs[:3]))
    np.testing.assert_allclose(fitted.coefficients, model.coefficients, atol=2e-12)
    np.testing.assert_allclose(fitted.state(fs[3])["n"], qs[3], atol=2e-10)


def test_response_and_pressure_derivatives_are_consistent():
    pure = [PureIsotherm("T", [5, .8, .65]), PureIsotherm("T", [3, 1.4, .92])]
    model = VEMC(pure, [.05, -.005, .02])
    f = np.array([.4,.7])
    base = model.state(f)
    for i in range(2):
        shift = np.eye(2)[i]*1e-5
        lo, hi = [model.state(f*np.exp(delta)) for delta in (-shift, shift)]
        np.testing.assert_allclose((hi["n"]-lo["n"])/2e-5, base["J"][:,i], rtol=2e-6)
        assert (hi["psi"]-lo["psi"])/2e-5 == pytest.approx(base["n"][i], rel=2e-6)
    np.testing.assert_allclose(base["J"], base["J"].T, atol=2e-14)
    np.testing.assert_array_equal(model.state([0,0])["n"], [0,0])
    np.testing.assert_allclose(model.state([0,1])["n"], [0,pure[1].loading(1)])


def test_calibration_domain_and_rank():
    pure = [PureIsotherm("T", [3,1,.65]), PureIsotherm("T", [3,2,1])]
    with pytest.raises(ValueError, match="capacity domain"):
        fit_model(pure, ([[1,1],[1,2]], [[2,1],[1,.5]]))
    with pytest.raises(ValueError, match="identify"):
        fit_model(pure, ([[1,1],[1,1]], [[1,.5],[1,.5]]))
    with pytest.raises(ValueError, match="separate binary"):
        fit_model(pure, None)


def test_package_entry_point_fits_pure_inputs_and_flags_range():
    pure = [PureIsotherm("T", [4,1,.65]), PureIsotherm("T", [3,.7,.85])]
    reference = VEMC(pure, [.02,.01,.03])
    p = np.geomspace(.01,10,14)
    curves = [(p, [c.loading(f) for f in p]) for c in pure]
    fs = [[1,1],[.5,.4],[.1,.2]]
    q = [reference.state(f)["n"] for f in fs]
    pred = train("VEMC_T", curves, (fs, q))
    np.testing.assert_allclose(pred([.7,.2])[:2],reference.state([.7,.2])["n"],rtol=2e-6)
    assert pred([0,20])[2]


@pytest.mark.xfail(strict=True, reason="Printed Table 4 aggregate for 13X not reproduced from Tables 1 and 3–4; see docs/models/vemc.md.")
def test_published_13x_co2_water_normalized_errors():
    # Wang and LeVan (2010), Tables 1, 3–4 and Eq. 16.
    # Each row lists temperature in Celsius, preloaded water in mol/kg,
    # experimental CO2 pressure (kPa) and loading (mol/kg) in pairs.
    series = [
        (0,1,[(.335,.941),(1.23,1.57),(2.98,2.15),(6.84,2.74),(19.5,3.34)]),
        (25,1,[(.368,.533),(1.46,.885),(4.32,1.41),(9.99,1.90),(25.5,2.37)]),
        (50,1,[(.651,.346),(1.64,.508),(3.11,.697),(6,.94),(10.8,1.22),(17.9,1.50),(27.1,1.80)]),
        (0,3.4,[(.554,.430),(1.29,.659),(3.33,1.08),(14.4,1.78)]),
        (25,3.4,[(1.788,.358),(3.549,.527),(8.09,.804),(23.63,1.249)]),
        (50,3.4,[(.914,.1085),(1.928,.156),(3.42,.202),(6.67,.278),(11.92,.368)]),
        (0,9.4,[(1.110,.1605),(2.101,.2362),(3.519,.3027),(6.65,.430)]),
        (25,9.4,[(2.844,.1245),(4.962,.1769),(7.57,.2193),(13.08,.298)]),
        (50,9.4,[(2.239,.0603),(4.522,.0905),(7.65,.1227),(11.09,.1485),(17.99,.1999)]),
    ]
    published = ([.006509,.0004884,2991,.07487,38.05],
                 [3.634e-6,2.408e-7,6852,.3974,-4.199])
    residuals = [[],[]]
    for temp, water, measurements in series:
        T = temp+273.15
        pure = [PureIsotherm("T", [a0/b0,100*b0*np.exp(E/T),t0+c/T])
                for a0,b0,E,t0,c in published]
        for col, pars in enumerate(([0,0,0],[.23,.0410,-.0418])):
            model = VEMC(pure, pars)
            for p, co2 in measurements:
                residuals[col].append(model.inverse_log([co2,water])[0]-np.log(p/100))
    error = [100*np.linalg.norm(r)/len(r) for r in residuals]
    np.testing.assert_allclose(error, [16.6,3.4], atol=.08, rtol=0)


def test_independent_quadrature_for_reported_13x_parameters():
    # Independently solve the two inverse IAST constraints in pure-component fugacity
    # coordinates, integrating the original Toth curves by quadrature.
    from scipy.integrate import quad
    from scipy.optimize import least_squares

    T = 298.15
    pars = [[.006509/.0004884,100*.0004884*np.exp(2991/T),.07487+38.05/T],
            [3.634e-6/2.408e-7,100*2.408e-7*np.exp(6852/T),.3974-4.199/T]]
    provider = VEMC([PureIsotherm("T", p) for p in pars], [.23,.0410,-.0418])
    def unary(i, logf):
        cap,k,t = pars[i]
        return cap*np.exp(-np.logaddexp(0.,-t*(np.log(k)+logf))/t)
    def spreading(i, logf):
        return quad(lambda u: unary(i, u), -100, logf, epsabs=1e-12)[0]
    for n1,n2 in ((.533,1.),(.358,3.4),(.1245,9.4)):
        def eqs(u):
            return [np.log(spreading(0,u[0])/spreading(1,u[1])),
                    np.log(n1/unary(0,u[0])+n2/unary(1,u[1]))]
        sol = least_squares(eqs,[-3.,-10.],gtol=1e-13,ftol=1e-13,xtol=1e-13)
        np.testing.assert_allclose(sol.fun,0,atol=2e-11)
        c1 = .46*n2 + .123*n1*n2 - .0627*n2**2
        c2 = .46*n1 - .1254*n1*n2 + .0615*n1**2
        expected = np.log(np.array([n1,n2])/(n1+n2)) + sol.x + [c1,c2]
        np.testing.assert_allclose(provider.inverse_log([n1,n2]),expected,atol=2e-9)
