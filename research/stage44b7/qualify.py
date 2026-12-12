"""Prospective B7 qualification; B6 reference routines are reused unchanged."""

from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from time import perf_counter
import json, gzip, sys
from research.stage44b7 import engine, new_model as m
from research.stage44b6 import experiment as reference
from research.stage44b7.recover import save

# Use the same mechanical model in every reference method.
reference.m = m
P = Path(__file__).resolve().parent


def cut(t, r):
    x = r["tree"]
    e = m.error(t, r["profile"], Q(r["width"]))
    N = len(m.geometry(t)[0])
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
        for g in {N * m.structure(t)[5][i][0] + m.structure(t)[5][i][1] for i in diff}
    )


def pairs(t):
    E = engine.Engine(m)
    rec = []
    cache = {}
    bench = []
    designs = []
    full = (1 << m.groups(t)) - 1

    def ask(j, p, w, idx):
        k = (j, p, w, tuple(idx))
        if k not in cache:
            e = m.error(t, p, w).project(idx)
            start = perf_counter()
            cache[k] = len(rec)
            rec.append(
                dict(
                    site=j,
                    profile=p,
                    width=str(w),
                    rows=list(idx),
                    seconds=0.0,
                    **E.decide(t, -1, j, idx, e, e),
                )
            )
            rec[-1]["seconds"] = perf_counter() - start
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
        ids = [ask(j, p, Q(1), m.maskrows(t, full)) for j in m.SITES[t]]
        cuts = {
            cut(t, r): i
            for i, r in enumerate(rec)
            if r["profile"] == p and r["width"] == "1" and r["status"] == "COLLISION"
        }
        for obj in ("count", "workload"):
            upper = full if all(rec[i]["status"] == "SEPARATED" for i in ids) else None
            uid = ids if upper is not None else []
            tried = []
            masks = sorted(range(full + 1), key=lambda x: (m.cost(t, x, obj), x))
            for _ in range(96):
                possible = [v for v in masks if all(v & c for c in cuts)]
                if not possible:
                    break
                cand = next(
                    (
                        v
                        for v in possible
                        if v not in tried
                        and (upper is None or m.cost(t, v, obj) < m.cost(t, upper, obj))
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
            lo = m.cost(t, possible[0], obj) if possible else None
            hi = m.cost(t, upper, obj) if upper is not None else None
            designs.append(
                dict(
                    profile=p,
                    objective=obj,
                    cuts=[dict(mask=c, receipt=i) for c, i in sorted(cuts.items())],
                    attempted=tried,
                    lower=lo,
                    upper=hi,
                    upper_mask=upper,
                    upper_receipts=uid,
                    status="IMPOSSIBLE"
                    if not possible
                    else "OPTIMAL"
                    if hi is not None and hi == lo
                    else "BOUNDED"
                    if hi is not None
                    else "UNKNOWN",
                )
            )
            print(t, p, obj, lo, hi, designs[-1]["status"], flush=True)
    save(
        f"fresh_pairs_{t}.json.gz",
        dict(topology=t, records=rec, benchmark=bench, designs=designs),
    )
    print(t, "pairs", len(rec), dict(Counter(r["status"] for r in rec)), flush=True)


def draw(t, p, f):
    # Sample the prescribed strata with the new seeds.
    import numpy as np
    from math import sqrt

    rng = np.random.default_rng(
        44700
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


def inference(t, p, f):
    from research.stage44b7.recover import classify

    # Set the model used by the shared classification routine.
    import research.stage44b7.recover as r

    r.m = m
    E = engine.Engine(m)
    out = []
    for ep in draw(t, p, f):
        outputs = []
        y = tuple(map(Q, ep["observed"]))
        for design, shift in (("sparse", Q(0)), ("full", Q(0))) + (
            (("full", Q(1, 50)),) if ep["episode"] < 2 else ()
        ):
            idx = m.subset(t, design)
            obs = tuple(y[i] + shift for i in idx)
            q = reference.finite(t, p, f, idx, obs)
            q["CID"] = classify(E, t, p, f, idx, obs)
            outputs.append(
                dict(design=design, shift=str(shift), rows=list(idx), methods=q)
            )
        out.append(dict(**ep, outputs=outputs))
        print(t, p, f, ep["episode"], flush=True)
    save(f"fresh_obs_{t}_{p}_{f}.json.gz", dict(episodes=out))


if __name__ == "__main__":
    if sys.argv[1] == "pairs":
        pairs(sys.argv[2])
    else:
        inference(*sys.argv[2:])
