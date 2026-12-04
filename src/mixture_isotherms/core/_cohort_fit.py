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
    best = None
    for start in starts:
        x = np.clip(np.log(np.maximum(start, np.exp(lo))), lo+1e-10, hi-1e-10)
        trial = least_squares(lambda v: residual(np.exp(v)), x, bounds=(lo, hi),
                              max_nfev=550, ftol=1e-9, xtol=1e-9, gtol=1e-9)
        if trial.success and np.isfinite(trial.cost) and (best is None or trial.cost < best.cost):
            best = trial
        if best is not None and best.cost < 1e-21:
            break
    if best is None:
        raise ValueError("no bounded multistart solution converged for this isotherm")
    return np.exp(best.x)


@lru_cache(maxsize=128)
def free(kind, data, limit):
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
    p = _solve(lambda v: (_unary(kind, f, v)-q)/norm, start, types, limit, extra)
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
def parameters(workflow, key):
    pure = [(np.asarray(f), np.asarray(q)) for f, q in key]
    # Keep the fugacity at which the multilayer loading diverges above the largest pure-component fugacity of the data.
    # This equals the paper's 0.095/bar bound for data covering 10 bar.
    limit = .95/max(f.max() for f, q in pure)
    kind = ("DSL" if workflow.startswith(("DSL_", "SEI_", "SIAST_")) else
            "DBET" if workflow.startswith("DBET") else
            "BET" if workflow.startswith("BET") else
            "S" if workflow.startswith("LRC_") or workflow == "IAST_S" else
            "T" if workflow.startswith("Toth_") else "L")
    independent = np.array([free(kind, d, limit) for d in key])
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
        types, start, unpack = _paired(kind, workflow.split("_")[-1], p, r)
    def resid(v):
        return np.concatenate([(_unary(kind, f, p_i)-q)/np.linalg.norm(q)
                               for (f,q),p_i in zip(pure,unpack(v))])
    return np.asarray(unpack(_solve(resid, start, types, limit)))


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
