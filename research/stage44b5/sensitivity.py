"""Predeclared prior, population-budget and common-bias sensitivity."""

from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from time import perf_counter
from collections import Counter, defaultdict
import numpy as np
import gzip, json, sys
from research.stage44b4 import laws, population as pop, methods as meth
from research.stage44b2 import model as m

P = Path(__file__).resolve().parent


@lru_cache(None)
def grid9(n):
    params = []
    sites = []
    exact = []
    prior = []
    values = []
    for j in range(-1, n):
        axes = [
            tuple(dict.fromkeys(lo + (hi - lo) * Q(i, 8) for i in range(9)))
            for lo, hi in m.domain(n, j, "broad")
        ]
        ps = list(product(*axes))
        qps = [(a, b, s, s * d) for a, b, s, d in ps]
        par = np.array(qps, float)
        C = np.array(m.coefficients(n, j), float)
        yy = par @ C.T
        for i in (0, len(ps) // 2, len(ps) - 1):
            assert (
                np.max(
                    np.abs(yy[i] - np.array(m.response(n, j, "broad", qps[i]), float))
                )
                < 1e-12
            )
        params.extend(ps)
        exact.extend(qps)
        sites.extend([j] * len(ps))
        values.extend(yy)
        prior.extend([(0.5 if j < 0 else 0.5 / n) / len(ps)] * len(ps))
    return dict(
        p=np.array(params, float),
        sites=np.array(sites),
        values=np.array(values),
        prior=np.array(prior),
        exact=tuple(exact),
    )


@lru_cache(None)
def weights(n, k, damage, shape):
    g = pop.grid(n, k) if k in (3, 5) else grid9(n)
    prior = np.zeros(len(g["sites"]))
    for j in range(-1, n):
        use = g["sites"] == j
        par = g["p"][use]
        w = np.ones(len(par))
        if shape == "center":
            for i, (lo, hi) in enumerate(m.domain(n, j, "broad")):
                if hi > lo:
                    t = (par[:, i] - float(lo)) / float(hi - lo)
                    w *= 1 + 4 * t * (1 - t)
        elif shape != "uniform":
            raise ValueError("unknown shape")
        prior[use] = w / w.sum() * ((1 - damage) if j < 0 else damage / n)
    assert np.isclose(prior.sum(), 1) and np.isclose(
        prior[g["sites"] >= 0].sum(), damage
    )
    return prior


def loglike(ep, idx, k, obs):
    n, p, f = ep["n"], ep["profile"], ep["family"]
    g = pop.grid(n, k) if k in (3, 5) else grid9(n)
    l = laws.law(n, p, f).project(idx)
    r = np.array(obs, float) - g["values"][:, list(idx)]
    if f == "gaussian":
        return l.density(r), 0
    e = laws.support(n, p, f, "matched", idx)

    def exact(i):
        v = (
            g["qvalues"][i]
            if "qvalues" in g
            else m.response(n, int(g["sites"][i]), "broad", g["exact"][i])
        )
        return tuple(x - v[j] for x, j in zip(obs, idx, strict=True))

    return laws.bounded_logdensity(l, r, e, exact)


def bmu(ep, idx, g, ll, prior, elapsed=0):
    w = meth.posterior(ll, prior)
    mask = meth.hpd(w) if w is not None else np.zeros(len(prior), bool)
    return meth.pack_population(g, w, mask, idx, "posterior", elapsed, len(prior), True)


def compact(r):
    return {
        k: r[k]
        for k in (
            "issued",
            "forced",
            "rejected",
            "site_support",
            "p_damage",
            "candidate_count",
            "estimate",
            "held_point",
            "held_interval",
            "param_width",
            "seconds",
            "evaluations",
        )
    }


def same(a, b):
    return (
        a["issued"] == b["issued"]
        and a["forced"] == b["forced"]
        and a["rejected"] == b["rejected"]
        and (
            a["p_damage"] is None
            and b["p_damage"] is None
            or a["p_damage"] is not None
            and b["p_damage"] is not None
            and abs(a["p_damage"] - b["p_damage"]) < 1e-10
        )
    )


def run(n):
    out = []
    bias = []
    budget = []
    checks = 0
    boundaries = 0
    for path in sorted((P.parent / "stage44b4").glob(f"episodes_{n}_*.json.gz")):
        with gzip.open(path, "rt") as f:
            eps = json.load(f)
        for ep in eps:
            base = {
                k: ep[k]
                for k in ("n", "profile", "family", "episode", "stratum", "site")
            }
            obs = tuple(map(Q, ep["observed"]))
            for design in ("force_all", "full"):
                o = next(
                    x
                    for x in ep["outputs"]
                    if x["design"] == design and x["arm"] == "matched"
                )
                idx = tuple(o["rows"])
                y = tuple(obs[i] for i in idx)
                start = perf_counter()
                ll, b = loglike(ep, idx, 5, y)
                cost = perf_counter() - start
                boundaries += b
                g = pop.grid(n, 5)
                for d, s in product((0.1, 0.5, 0.9), ("uniform", "center")):
                    start = perf_counter()
                    r = bmu(ep, idx, g, ll, weights(n, 5, d, s))
                    r["seconds"] = cost + perf_counter() - start
                    if d == 0.5 and s == "uniform":
                        assert same(r, o["methods"]["BMU"]), (
                            base,
                            design,
                            r["p_damage"],
                            o["methods"]["BMU"]["p_damage"],
                        )
                        checks += 1
                    out.append(
                        dict(
                            **base, design=design, damage_prior=d, shape=s, **compact(r)
                        )
                    )
                if design == "full" and ep["episode"] in (
                    0,
                    1,
                    2,
                    3,
                    8,
                    9,
                    10,
                    11,
                    16,
                    17,
                    20,
                    21,
                ):
                    for k in (3, 5, 9):
                        if k == 5:
                            r = o["methods"]["BMU"]
                        elif k == 3:
                            r = o["methods"]["BMU_grid3"]
                        else:
                            g9 = grid9(n)
                            start = perf_counter()
                            ll9, b = loglike(ep, idx, 9, y)
                            boundaries += b
                            r = bmu(ep, idx, g9, ll9, weights(n, 9, 0.5, "uniform"))
                            r["seconds"] = perf_counter() - start
                        budget.append(dict(**base, grid=k, **compact(r)))
                if design == "full" and ep["episode"] in (0, 1):
                    l = laws.law(n, ep["profile"], ep["family"]).project(idx)
                    for delta in (Q(-1, 50), Q(1, 50)):
                        shifted = tuple(x + delta for x in y)
                        corrected = tuple(x - delta for x in shifted)
                        assert corrected == y
                        for arm, data in (
                            ("unmodeled", shifted),
                            ("corrected", corrected),
                        ):
                            ll2, b = loglike(ep, idx, 5, data)
                            boundaries += b
                            r = bmu(ep, idx, g, ll2, weights(n, 5, 0.5, "uniform"))
                            rm = meth.continuous(n, idx, np.array(data, float), l)
                            cid = meth.cid(
                                n, ep["profile"], ep["family"], "matched", idx, data
                            )
                            if arm == "corrected":
                                assert same(r, o["methods"]["BMU"])
                                assert (
                                    rm["issued"]
                                    == o["methods"]["RM_continuous"]["issued"]
                                    and abs(
                                        rm["objective"]
                                        - o["methods"]["RM_continuous"]["objective"]
                                    )
                                    < 1e-8
                                )
                                assert (
                                    cid["issued"] == o["methods"]["CID"]["issued"]
                                    and cid["site_support"]
                                    == o["methods"]["CID"]["site_support"]
                                    and cid["rejected"]
                                    == o["methods"]["CID"]["rejected"]
                                )
                            bias.append(
                                dict(
                                    **base,
                                    shift=str(delta),
                                    arm=arm,
                                    rows=list(idx),
                                    observed=[str(x) for x in data],
                                    BMU=compact(r),
                                    RM_continuous=rm,
                                    CID=cid,
                                )
                            )
        print(
            n,
            path.name,
            "prior rows",
            len(out),
            "budget",
            len(budget),
            "bias",
            len(bias),
            flush=True,
        )
    result = dict(
        priors=out,
        budget=budget,
        bias=bias,
        baseline_checks=checks,
        boundary_checks=boundaries,
    )
    with gzip.GzipFile(
        filename=str(P / f"sensitivity_{n}.json.gz"), mode="wb", mtime=0
    ) as f:
        f.write(json.dumps(result, separators=(",", ":"), allow_nan=False).encode())
    print("completed", n, checks, boundaries, flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]))
