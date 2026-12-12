"""Frozen pair/design and truth-known qualification; no fitted parameters."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from functools import lru_cache
from time import perf_counter
from collections import Counter
import gzip, json, sys
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import norm
from math import ceil, sqrt
from research.stage44b3.joint import Error
from research.stage44b4 import laws, methods as meth
from research.stage44b6 import model as m, oracle as o

P = Path(__file__).resolve().parent


def save(name, data):
    with gzip.GzipFile(filename=str(P / name) + ".tmp", mode="wb", mtime=0) as f:
        f.write(json.dumps(data, separators=(",", ":"), allow_nan=False).encode())
    Path(str(P / name) + ".tmp").replace(P / name)


def pair(t, j, p, w, idx):
    e = m.error(t, p, w).project(idx)
    return dict(
        site=j, profile=p, width=str(w), rows=list(idx), **o.decide(t, -1, j, idx, e, e)
    )


def cut(t, r):
    x = r["tree"]
    p = r["profile"]
    e = m.error(t, p, Q(r["width"]))
    h = m.response(t, -1, tuple(map(Q, x["ph"])))
    d = m.response(t, r["site"], tuple(map(Q, x["pd"])))
    eh = e.offset(x["zh"])
    ed = e.offset(x["zd"])
    diff = [
        i
        for i, (a, b, c, f, (lo, hi)) in enumerate(zip(h, d, eh, ed, e.residual))
        if abs(a + c - b - f) > hi - lo
    ]
    assert not set(diff) & set(r["rows"])
    return sum(
        1 << g
        for g in {4 * m.structure(t)[5][i][0] + m.structure(t)[5][i][1] for i in diff}
    )


def pairs(t):
    rec = []
    cache = {}
    bench = []
    designs = []

    def ask(j, p, w, idx):
        k = (j, p, w, tuple(idx))
        if k not in cache:
            cache[k] = len(rec)
            rec.append(pair(t, j, p, w, tuple(idx)))
        return cache[k]

    for p, w, j, name in product(
        m.PROFILES, (Q(1, 2), Q(1)), m.SITES[t], ("sparse", "distributed", "full")
    ):
        bench.append(
            dict(
                profile=p,
                width=str(w),
                site=j,
                design=name,
                receipt=ask(j, p, w, m.subset(t, name)),
            )
        )
    for p in m.PROFILES:
        ids = [ask(j, p, Q(1), m.maskrows(t, 255)) for j in m.SITES[t]]
        cuts = {
            cut(t, r): i
            for i, r in enumerate(rec)
            if r["profile"] == p and r["width"] == "1" and r["status"] == "COLLISION"
        }
        for obj in ("count", "workload"):
            upper = 255 if all(rec[i]["status"] == "SEPARATED" for i in ids) else None
            uid = ids if upper is not None else []
            tried = []
            masks = sorted(range(256), key=lambda x: (m.cost(x, obj), x))
            for _ in range(12):
                possible = [v for v in masks if all(v & c for c in cuts)]
                if not possible:
                    break
                cand = next(
                    (
                        v
                        for v in possible
                        if v not in tried
                        and (upper is None or m.cost(v, obj) < m.cost(upper, obj))
                    ),
                    None,
                )
                if cand is None:
                    break
                tried.append(cand)
                rr = []
                for j in m.SITES[t]:
                    i = ask(j, p, Q(1), m.maskrows(t, cand))
                    rr.append(i)
                    if rec[i]["status"] == "COLLISION":
                        cuts.setdefault(cut(t, rec[i]), i)
                        break
                if len(rr) == 3 and all(rec[i]["status"] == "SEPARATED" for i in rr):
                    upper = cand
                    uid = rr
            possible = [v for v in masks if all(v & c for c in cuts)]
            lower = m.cost(possible[0], obj) if possible else None
            hi = m.cost(upper, obj) if upper is not None else None
            designs.append(
                dict(
                    profile=p,
                    objective=obj,
                    cuts=[dict(mask=c, receipt=i) for c, i in sorted(cuts.items())],
                    attempted=tried,
                    lower=lower,
                    upper=hi,
                    upper_mask=upper,
                    upper_receipts=uid,
                    status="IMPOSSIBLE"
                    if not possible
                    else "OPTIMAL"
                    if hi is not None and hi == lower
                    else "BOUNDED"
                    if hi is not None
                    else "UNKNOWN",
                )
            )
    out = dict(topology=t, records=rec, benchmark=bench, designs=designs)
    save(f"pairs_{t}.json.gz", out)
    print(
        t,
        "pair receipts",
        len(rec),
        Counter(r["status"] for r in rec),
        "benchmark",
        Counter(rec[b["receipt"]]["status"] for b in bench),
        "designs",
        [
            (r["profile"], r["objective"], r["lower"], r["upper"], r["status"])
            for r in designs
        ],
        flush=True,
    )


@lru_cache(None)
def grid(t):
    ss = []
    pp = []
    val = []
    weights = []
    exact = []
    for j in (-1,) + m.SITES[t]:
        p = list(
            product(tuple(Q(i, 2) for i in range(-2, 3)), repeat=len(m.root(t, j)))
        )
        v = m.fast(t, j, np.array(p, float))
        exact.extend(p)
        ss.extend([j] * len(p))
        pp.extend([tuple(x) + (Q(0),) * (4 - len(x)) for x in p])
        val.extend(v)
        weights.extend([(0.5 if j < 0 else 0.5 / 3) / len(p)] * len(p))
        for k in (0, len(p) // 2, len(p) - 1):
            assert (
                np.max(np.abs(v[k] - np.array(m.response(t, j, p[k]), float))) < 1e-10
            )
    return dict(
        sites=np.array(ss),
        p=np.array(pp, float),
        values=np.array(val),
        prior=np.array(weights),
        exact=tuple(exact),
    )


def law(t, p, f, idx):
    e = m.error(t, p).project(idx)
    n = len(idx)
    B = np.array(e.columns, float).reshape(-1, n).T
    B = B[:, np.any(B != 0, axis=0)]
    return laws.Law(
        np.array(e.center, float),
        B,
        np.array([(float(b - a) / 2) for a, b in e.residual]),
        f,
    )


def support(t, p, f, idx):
    e = m.error(t, p).project(idx)
    if f == "bounded":
        return e
    cols = tuple(v for v in e.columns if any(v))
    k = len(idx) + len(cols)
    u = Q(ceil(norm.isf(0.05 / (2 * k)) / sqrt(3) * 10**12), 10**12)
    return Error(
        e.center,
        tuple(tuple(x * u for x in v) for v in cols),
        tuple((a * u, b * u) for a, b in e.residual),
    )


def draw(t, p, f):
    rng = np.random.default_rng(
        44600
        + 100 * m.TOPO.index(t)
        + 10 * m.PROFILES.index(p)
        + ("bounded", "gaussian").index(f)
    )
    e = m.error(t, p)
    for i in range(12):
        j = -1 if i % 2 == 0 else int(rng.choice(m.SITES[t]))
        n = len(m.root(t, j))
        tag = (
            "grid"
            if i < 4
            else "interior"
            if i < 8
            else "edge"
            if i < 10
            else "outside"
        )
        if tag == "grid":
            par = tuple(Q(int(x), 2) for x in rng.integers(-2, 3, n))
        elif tag == "edge":
            par = tuple(Q(int(x)) for x in rng.choice([-1, 1], n))
        else:
            par = tuple(Q(int(x), 1000) for x in rng.integers(-999, 1000, n))
        if tag == "outside":
            par = par[:1] + (Q(3),) + par[2:] if j < 0 else par[:3] + (Q(-5),)
        truth = m.response(t, j, par)
        if f == "bounded":

            def u():
                return Q(
                    int(
                        rng.choice([-1000, 1000])
                        if tag == "edge"
                        else rng.integers(-1000, 1001)
                    ),
                    1000,
                )

            z = tuple(u() for _ in e.columns)
            r = tuple((b - a) / 2 * u() for a, b in e.residual)
            noise = tuple(a + b for a, b in zip(e.offset(z), r))
        else:
            z = tuple(float(x) for x in rng.normal(0, 1 / sqrt(3), len(e.columns)))
            r = tuple(
                float((b - a) / 2) * float(rng.normal(0, 1 / sqrt(3)))
                for a, b in e.residual
            )
            noise = tuple(
                Q(
                    round(
                        (
                            float(c)
                            + sum(float(v[i]) * q for v, q in zip(e.columns, z))
                            + r[i]
                        )
                        * 10**9
                    ),
                    10**9,
                )
                for i, c in enumerate(e.center)
            )
        y = tuple(a + b for a, b in zip(truth, noise))
        yield dict(
            topology=t,
            profile=p,
            family=f,
            episode=i,
            stratum=tag,
            site=j,
            params=list(map(str, par)),
            truth=list(map(str, truth)),
            observed=list(map(str, y)),
            latent=list(map(str, z)),
            residual=list(map(str, r)),
        )


def finite(t, p, f, idx, y):
    start = perf_counter()
    g = grid(t)
    l = law(t, p, f, idx)
    a = np.array(y, float)
    res = a - g["values"][:, list(idx)]
    L = np.linalg.cholesky(l.cov)
    s = np.linalg.solve(L, (res - l.center).T).T
    ss = np.sum(s * s, axis=1)
    j = int(np.argmin(ss))
    h = float(ss[g["sites"] < 0].min())
    d = float(ss[g["sites"] >= 0].min())
    label = None if abs(h - d) <= 1e-9 * (1 + min(h, d)) else int(d < h)
    rm = meth.pack_point(
        g["sites"][j],
        g["p"][j],
        g["values"][j],
        idx,
        label,
        "point",
        perf_counter() - start,
        len(ss),
        dict(
            objective=float(ss[j]),
            site_support=sorted(
                set(map(int, g["sites"][np.abs(ss - ss[j]) <= 1e-9 * (1 + ss[j])]))
            ),
        ),
    )
    start = perf_counter()
    if f == "bounded":

        def exact(i):
            return tuple(
                v - m.response(t, int(g["sites"][i]), g["exact"][i])[r]
                for v, r in zip(y, idx)
            )

        ll, bc = laws.bounded_logdensity(l, res, m.error(t, p).project(idx), exact)
    else:
        ll = l.density(res)
        bc = 0
    w = meth.posterior(ll, g["prior"])
    mask = meth.hpd(w) if w is not None else np.zeros(len(ss), bool)
    out = {
        "RM_grid": rm,
        "BMU": meth.pack_population(
            g, w, mask, idx, "posterior", perf_counter() - start, len(ss), True
        ),
    }
    out["BMU"]["boundary_exact_checks"] = bc
    for kind in ("sidak", "bonferroni", "joint"):
        start = perf_counter()
        mask = l.accepts(res, kind)
        out["EDMF_" + kind] = meth.pack_population(
            g,
            g["prior"] * mask,
            mask,
            idx,
            "candidate",
            perf_counter() - start,
            len(ss),
        )
    start = perf_counter()
    sol = []
    evals = 0
    fail = 0
    for j in (-1,) + m.SITES[t]:
        inds = np.flatnonzero(g["sites"] == j)
        i = int(inds[np.argmin(ss[inds])])
        best = (float(ss[i]), np.array(g["exact"][i], float))

        def fun(x):
            return np.linalg.solve(L, m.fast(t, j, x)[list(idx)] - a + l.center)

        n = len(best[1])
        for x in (np.zeros(n), np.full(n, 0.5), best[1].copy()):
            s = least_squares(
                fun, x, bounds=(-1, 1), max_nfev=80, ftol=1e-10, gtol=1e-10, xtol=1e-10
            )
            evals += s.nfev
            fail += not s.success
            v = float(s.fun @ s.fun)
            if v < best[0]:
                best = (v, s.x)
        sol.append((j, *best))
    j, s, par = min(sol, key=lambda x: x[1])
    h = sol[0][1]
    d = min(x[1] for x in sol[1:])
    label = None if abs(h - d) <= 1e-9 * (1 + min(h, d)) else int(d < h)
    out["RM_continuous"] = meth.pack_point(
        j,
        list(par) + [0.0] * (4 - len(par)),
        m.fast(t, j, par),
        idx,
        label,
        "point",
        perf_counter() - start,
        evals + len(ss),
        dict(
            objective=s,
            failed_starts=fail,
            site_support=[int(k) for k, v, _ in sol if abs(v - s) <= 1e-9 * (1 + s)],
            optimizer="numerical multistart; no global proof",
        ),
    )
    return out


def cid(t, p, f, idx, y):
    start = perf_counter()
    e = support(t, p, f, idx)
    records = [
        dict(site=j, **o.decide(t, j, None, idx, e, y=y)) for j in (-1,) + m.SITES[t]
    ]
    possible = [r["site"] for r in records if r["status"] != "SEPARATED"]
    compat = [r["site"] for r in records if r["status"] == "COLLISION"]
    labels = {int(j >= 0) for j in possible}
    issue = next(iter(labels)) if compat and len(labels) == 1 else None
    held = [i for i in m.subset(t, "full") if i not in idx]
    interval = None
    if possible:
        enc = [o.enclose(t, j, m.root(t, j)) for j in possible]
        if all(x is not None for x in enc):
            interval = [
                [
                    float(
                        min(
                            c[i] - sum(abs(g[i]) for g in G) - r[i]
                            for c, G, r, q in enc
                        )
                    ),
                    float(
                        max(
                            c[i] + sum(abs(g[i]) for g in G) + r[i]
                            for c, G, r, q in enc
                        )
                    ),
                ]
                for i in held
            ]
    return dict(
        issued=issue,
        forced=issue,
        rejected=not possible,
        site_support=possible,
        compatible=compat,
        estimate=None,
        held_point=None,
        held_interval=interval,
        param_width=None,
        candidate_count=None,
        p_damage=None,
        seconds=perf_counter() - start,
        evaluations=len(records),
        kind="certificate",
        unknown=sum(r["status"] == "UNKNOWN" for r in records),
        receipts=records,
    )


def inference(t, p, f):
    out = []
    for ep in draw(t, p, f):
        outputs = []
        y = tuple(map(Q, ep["observed"]))
        for design, shift in (("sparse", Q(0)), ("full", Q(0))) + (
            (("full", Q(1, 50)),) if ep["episode"] < 2 else ()
        ):
            idx = m.subset(t, design)
            obs = tuple(y[i] + shift for i in idx)
            r = finite(t, p, f, idx, obs)
            r["CID"] = cid(t, p, f, idx, obs)
            outputs.append(
                dict(design=design, shift=str(shift), rows=list(idx), methods=r)
            )
        out.append(dict(**ep, outputs=outputs))
        print(t, p, f, ep["episode"], flush=True)
    save(f"episodes_{t}_{p}_{f}.json.gz", out)


if __name__ == "__main__":
    if sys.argv[1] == "pairs":
        pairs(sys.argv[2])
    else:
        inference(*sys.argv[2:])
