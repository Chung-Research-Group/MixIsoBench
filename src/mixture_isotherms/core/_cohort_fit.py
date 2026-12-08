"""Unary and constrained two-isotherm regressions for binary equilibrium models."""

from functools import lru_cache
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit

from ._cohort_equations import multisite_pure
from .models import fit_pure, one_site


def data_key(pure):
    if len(pure) != 2:
        raise ValueError("two pure-component isotherms at one temperature are required")
    packed = []
    for pressure, loading in pure:
        f, q = np.asarray(pressure, float), np.asarray(loading, float)
        if f.ndim != 1 or f.shape != q.shape or not (np.isfinite(f).all() and np.isfinite(q).all()):
            raise ValueError("pure-component data must be paired, finite, one-dimensional arrays")
        if np.any(f < 0) or np.any(q < 0) or np.any(q[f == 0] != 0):
            raise ValueError("nonnegative absolute loadings with zero loading at zero fugacity are required")
        keep = f > 0
        if len(np.unique(f[keep])) < 2 or not np.any(q[keep] > 0):
            raise ValueError("insufficient positive-pressure unary data")
        order = np.argsort(f[keep], kind="stable")
        packed.append((tuple(f[keep][order]), tuple(q[keep][order])))
    return tuple(packed)


def _unary(kind, f, p):
    if kind in {"DSL", "DBET"}:
        site = "BET" if kind == "DBET" else "L"
        a, b = np.array_split(p, 2)
        return _unary(site, f, a) + _unary(site, f, b)
    q, b = p[:2]
    u = b*f
    if kind == "L":
        return q*u/(1+u)
    if kind == "S":
        return q*expit(p[2]*np.log(u))
    if kind == "T":
        return q*np.exp(-np.logaddexp(0., -p[2]*np.log(u))/p[2])
    if kind == "BET":
        v = p[2]*f
        return q*u/((1-v)*(1+u-v))
    raise ValueError(kind)


def _solve(residual, initial, types, limit, alternatives=()):
    bounds = {"q": (1e-12, 1e6), "b": (1e-12, 1e10), "s": (.1, 5.),
              "t": (.1, 1.), "l": (min(1e-12, limit*1e-6), limit), "a": (1., 20.),
              # Fits with a temperature term (temperature.py): u = -dU/(R T_ref) of an affinity, and
              # c = a capacity divided by the largest loading of the data.
              "u": (.05, 80.), "c": (1e-3, 1e3)}
    lo, hi = np.log([bounds[k] for k in types]).T
    # Deterministic starts cover both affinity orderings and capacity partitions.
    rng = np.random.default_rng(603)
    starts = [np.asarray(initial), *alternatives]
    starts += [initial*np.exp(rng.normal(0, .55, len(types))) for _ in range(2)]
    # Keep the lowest cost, also of a start that stops at the evaluation limit: keeping only
    # converged starts discarded the best start or failed the fit when every start reached the limit.
    best = None
    for start in starts:
        x = np.clip(np.log(np.maximum(start, np.exp(lo))), lo+1e-10, hi-1e-10)
        trial = least_squares(lambda v: residual(np.exp(v)), x, bounds=(lo, hi),
                              max_nfev=550, ftol=1e-9, xtol=1e-9, gtol=1e-9)
        if np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
        if best is not None and best.cost < 1e-21:
            break
    if best is None:
        raise ValueError("no bounded multistart solution gave a finite cost for this isotherm")
    return np.exp(best.x)


def _solve_fixed(residual, initial, types, limit, alternatives=(), fixed=None):
    """``_solve`` with the parameters at the indices of ``fixed`` held at the given values.

    Returns the full parameter vector, with the held values in place.
    """
    if not fixed:
        return _solve(residual, initial, types, limit, alternatives)
    keep = [i for i in range(len(types)) if i not in fixed]

    def full(z):
        v = np.empty(len(types))
        v[keep] = z
        for i, value in fixed.items():
            v[i] = value
        return v

    z = _solve(lambda x: residual(full(x)), [initial[i] for i in keep], "".join(types[i] for i in keep), limit,
               [[a[i] for i in keep] for a in alternatives])
    return full(z)


def saturation_slopes(saturation, data):
    """The multilayer constants ell = 1/f_sat of the two gases, or None where the saturation fugacity is not given.

    ``saturation`` holds one saturation fugacity (bar) or None for each gas. A BET term diverges at f = 1/ell,
    so a given saturation fugacity must exceed the largest pure-component fugacity of its gas.
    """
    if saturation is None:
        return (None, None)
    if len(saturation) != 2:
        raise ValueError("give one saturation fugacity or None for each of the two gases")
    out = []
    for i, (value, (f, q)) in enumerate(zip(saturation, data)):
        if value is None:
            out.append(None)
            continue
        value = float(value)
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"the saturation fugacity of gas {i + 1} must be positive and finite")
        if value <= max(f):
            raise ValueError(f"the saturation fugacity of gas {i + 1} ({value:g} bar) must exceed its largest "
                             f"pure-component fugacity ({max(f):g} bar)")
        out.append(1.0 / value)
    return tuple(out)


@lru_cache(maxsize=128)
def free(kind, data, limit, ell=None):
    """Fit one pure-component isotherm. For BET and DBET, ``ell`` = 1/f_sat holds the multilayer constant
    of every site at a known saturation fugacity; None fits it."""
    f, q = (np.asarray(x, float) for x in data)
    counts = {"L": 2, "DSL": 4, "S": 3, "T": 3, "BET": 3, "DBET": 6}
    if len(np.unique(f)) < counts[kind]:
        raise ValueError(f"{kind} requires at least {counts[kind]} distinct positive fugacities per gas")
    direct = {"L": "langmuir", "DSL": "dsl", "T": "toth"}
    if kind in direct:
        return np.array(fit_pure(direct[kind], f, q).parameters)
    L = free("L", data, limit)
    norm = np.linalg.norm(q)
    if kind == "S":
        types, start = "qbs", [*L, 1.]
        extra = [[*L, e] for e in (.4, 2.)]
    elif kind == "BET":
        types, start = "qbl", [*L, limit*.05]
        extra = [[*L, limit*e] for e in (1e-5, .8)]
    else:
        d = free("DSL", data, limit)
        if d[1] == d[3]:
            # The DSL fit has one site (models.SAME_SITE). Start from one term with nearly all the capacity:
            # starts with two similar terms stop at the evaluation limit. The result goes through the same
            # rule below.
            total = d[0] + d[2]
            d = np.array([(1 - 1e-4)*total, d[1], 1e-4*total, 1.01*d[3]])
        types = "qblqbl"
        start = [*d[:2], limit*.002, *d[2:], limit*.2]
        extra = [[*d[:2], limit*.2, *d[2:], limit*.002],
                 [*d[:2], limit*.01, *d[2:], limit*.01]]
    fixed = None
    if ell is not None:
        fixed = {2: ell} if kind == "BET" else {2: ell, 5: ell}
    p = _solve_fixed(lambda v: (_unary(kind, f, v)-q)/norm, start, types, limit, extra, fixed)
    if kind == "DBET" and p[1]-p[2] < p[4]-p[5]:
        p = np.r_[p[3:], p[:3]]
    if kind == "DBET":
        # Two BET terms that the data do not separate are one site (see models.SAME_SITE).
        single = one_site(f, (p[0], p[3]), ((p[1], p[2]), (p[4], p[5])),
                          lambda x, shape: _unary("BET", x, [1., *shape]))
        if single is not None:
            half, (b, ell) = single
            p = np.array([half, b, ell, half, b, ell])
    return p


@lru_cache(maxsize=128)
def parameters(workflow, key, saturation=None):
    """Fitted parameters of ``workflow`` for the pure-component data ``key``.

    ``saturation``: a saturation fugacity (bar) or None for each gas. The BET and DBET workflows then hold
    the multilayer constant of that gas at 1/f_sat. Other workflows ignore it.
    """
    pure = [(np.asarray(f), np.asarray(q)) for f, q in key]
    # Keep the fugacity at which the multilayer loading diverges above the largest pure-component fugacity of the data.
    # This equals the paper's 0.095/bar bound for data covering 10 bar.
    limit = .95/max(f.max() for f, q in pure)
    kind = ("DSL" if workflow.startswith(("DSL_", "SEI_", "SIAST_")) else
            "DBET" if workflow.startswith("DBET") else
            "BET" if workflow.startswith("BET") else
            "S" if workflow.startswith("LRC_") or workflow == "IAST_S" else
            "T" if workflow.startswith("Toth_") else "L")
    ells = saturation_slopes(saturation, key) if kind in ("BET", "DBET") else (None, None)
    independent = np.array([free(kind, d, limit, e) for d, e in zip(key, ells)])
    if workflow.startswith("DSL_sequential_"):
        return sequential(workflow.split("_")[-1], key, independent, limit)
    constrained = (workflow in {"EL_common", "LRC_consistent", "BET_common", "multisite_Langmuir"}
                   or workflow.startswith(("DSL_common_", "DBET_common_", "Toth_")))
    if not constrained:
        return independent
    p, r = independent
    if workflow == "multisite_Langmuir":
        capacity = 2 * max(p[0],r[0])
        start = [capacity, capacity/p[0], capacity/r[0], p[0]*p[1]/capacity, r[0]*r[1]/capacity]
        def multi_resid(v):
            return np.concatenate([(multisite_pure(f,v[0],v[1+i],v[3+i])-q)/np.linalg.norm(q)
                                   for i,(f,q) in enumerate(pure)])
        if sum(len(set(f)) for f,_ in pure) < 5:
            raise ValueError("multisite Langmuir requires five independent unary observations")
        return _solve(multi_resid, start, "qaabb", limit)
    mean_q = np.sqrt(p[0]*r[0])
    fixed = None                                     # indices of parameters held at a given value
    if workflow == "EL_common":
        types, start = "qbb", [mean_q, p[1], r[1]]
        def unpack(z):
            return [z[[0,1]], z[[0,2]]]
    elif workflow == "LRC_consistent":
        types, start = "qbsbs", [mean_q/np.sqrt(p[2]*r[2]), *p[1:], *r[1:]]
        def unpack(z):
            return [[z[0]*z[2],z[1],z[2]], [z[0]*z[4],z[3],z[4]]]
    elif workflow == "BET_common":
        types, start = "qblbl", [mean_q, *p[1:], *r[1:]]
        fixed = {i: e for i, e in zip((2, 4), ells) if e is not None}
        def unpack(z):
            return [z[[0,1,2]], z[[0,3,4]]]
    elif workflow == "Toth_consistent":
        types, start = "qbbt", [mean_q, p[1], r[1], np.sqrt(p[2]*r[2])]
        def unpack(z):
            return [z[[0,1,3]], z[[0,2,3]]]
    elif workflow == "Toth_common_exponent_free_q":
        types, start = "qbqbt", [*p[:2], *r[:2], np.sqrt(p[2]*r[2])]
        def unpack(z):
            return [z[[0,1,4]], z[[2,3,4]]]
    else:
        pairing = workflow.split("_")[-1]
        types, start, unpack = _paired(kind, pairing, p, r)
        if kind == "DBET":
            # The multilayer constants of gas 1 follow the five or six site parameters, then those of gas 2.
            # In EES the second gas has no multilayer term.
            n0 = 5 if pairing == "EES" else 6
            slots = [(n0, ells[0]), (n0 + 1, ells[0])]
            if pairing != "EES":
                slots += [(n0 + 2, ells[1]), (n0 + 3, ells[1])]
            fixed = {i: e for i, e in slots if e is not None}
    def resid(v):
        return np.concatenate([(_unary(kind, f, p_i)-q)/np.linalg.norm(q)
                               for (f,q),p_i in zip(pure,unpack(v))])
    return np.asarray(unpack(_solve_fixed(resid, start, types, limit, (), fixed)))


def stronger(sites):
    """Index of the gas with the larger Henry constant, sum of q*b over its sites."""
    henry = [float(np.sum(np.asarray(s)[0::2] * np.asarray(s)[1::2])) for s in sites]
    return int(henry[1] > henry[0])


def place(scheme, sites, b):
    """Sites of the weaker gas: one affinity b and the total capacity of the stronger gas.

    EES puts it on both sites with the capacities of the stronger gas. PP puts the total capacity on the
    site with the larger affinity, PN on the site with the smaller affinity. On the other site the weaker
    gas has no capacity and no affinity.
    """
    c1, c2 = sites[0], sites[2]
    if scheme == "EES":
        return [c1, b, c2, b]
    if scheme == "PP":
        return [c1 + c2, b, 0., 0.]
    if scheme == "PN":
        return [0., 0., c1 + c2, b]
    raise ValueError(f"unknown site scheme {scheme!r}")


def sequential(scheme, key, independent, limit):
    """Sequential fit of Nguyen et al. (2022): the DSL of the stronger gas first, then one affinity of the other gas.

    The other gas is a Langmuir isotherm whose capacity is the total capacity of the stronger gas. Only its
    affinity is fitted. ``scheme`` (EES, PP or PN) then places it on the sites of the stronger gas.
    """
    k = stronger(independent)
    d = np.array(independent[k], dtype=float)
    if d[1] < d[3]:                                   # the first site has the larger affinity
        d = d[[2, 3, 0, 1]]
    total = d[0] + d[2]
    f, q = (np.asarray(x, float) for x in key[1 - k])
    lang = free("L", key[1 - k], limit)
    start = [lang[0] * lang[1] / total]               # the same Henry constant
    norm = np.linalg.norm(q)
    b, = _solve(lambda v: (_unary("L", f, [total, v[0]]) - q) / norm, start, "b", limit, [[lang[1]]])
    out = [None, None]
    out[k], out[1 - k] = d, np.array(place(scheme, d, b), dtype=float)
    return np.array(out)


def _paired(kind, pairing, p, r):
    # Sort DSL sites by b. In dual-site BET, order by b_S-b_L.
    is_bet = kind == "DBET"
    width = 3 if is_bet else 2
    crossed = pairing == "crossed"
    ees = pairing == "EES"
    def gap(v):
        if is_bet:
            return max(v[1]-v[2] - max(v[4]-v[5], -v[2]), 1e-9)
        return max(v[1]-v[3], 1e-9)
    cap_second = r[[width,0]] if crossed else r[[0,width]]
    capacities = np.sqrt(p[[0,width]] * cap_second)
    start = [*capacities, p[width+1], gap(p), r[width+1]]
    types = "qqbbb"
    if not ees:
        start.append(gap(r))
        types += "b"
    if is_bet:
        start.extend(p[[2,5]])
        types += "ll"
        if not ees:
            start.extend(r[[2,5]])
            types += "ll"
    def unpack(z):
        c1, c2, low1, gap1, low2 = z[:5]
        a,b = (c2,c1) if crossed else (c1,c2)
        if not is_bet:
            high2 = low2 if ees else low2+z[5]
            return [[c1,low1+gap1,c2,low1], [a,high2,b,low2]]
        i = 5 if ees else 6
        ell1, ell2 = z[i:i+2]
        high1 = ell1 + max(low1-ell2, -ell1) + gap1
        if ees:
            second = [a,low2,0.,b,low2,0.]
        else:
            ell3,ell4 = z[i+2:i+4]
            high2 = ell3 + max(low2-ell4, -ell3) + z[5]
            second = [a,high2,ell3,b,low2,ell4]
        return [[c1,high1,ell1,c2,low1,ell2],second]
    return types,start,unpack
