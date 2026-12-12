"""Post-frozen exact ratio certificates and rationally checked collision proposals."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import gzip, hashlib, json, random, time, resource
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, milp, Bounds, LinearConstraint
import model as m
from experiment import master, SETTINGS, minimal, write

HERE = Path(__file__).resolve().parent


@lru_cache(maxsize=16384)
def ratio_table(n, site, box):
    # For fixed loss, effective-rate ratio is a positive linear-fractional
    # function of the common material / fixture multiplier ratio. Loss
    # affects only one effective rate monotonically. Thus corners suffice.
    values = []
    for t, u in product(*[tuple(set(box[j])) for j in (0, 1)]):
        for loss in tuple(set(box[3])) if site >= 0 else (None,):
            p = (t, u, box[2][0]) if site < 0 else (t, u, box[2][0], loss)
            k, f, g = m.rates(n, site, p)
            values.append(tuple(m.effective(x, y) for x, y in zip(k, f)))
    ratio = tuple(
        tuple(
            (min(a[i] / a[j] for a in values), max(a[i] / a[j] for a in values))
            for j in range(n)
        )
        for i in range(n)
    )
    return ratio


def mul(a, b):
    return a[0] * b[0], a[1] * b[1]


def inv(a):
    return 1 / a[1], 1 / a[0]


def inter(a, b):
    return max(a[0], b[0]), min(a[1], b[1])


@lru_cache(maxsize=16384)
def box_data(n, site, box):
    k0, k1, f0, f1, g0, g1 = m.rate_bounds(n, site, box)
    lo = tuple(m.effective(k, f) for k, f in zip(k0, f0))
    hi = tuple(m.effective(k, f) for k, f in zip(k1, f1))
    return lo, hi, g0, g1


def b_over_a(n, site, box, i, j, rt):
    lo, hi, g0, g1 = box_data(n, site, box)
    terms = [rt[k][j] for k in range(n) if k != i]
    return g0 / hi[j] + sum(x[0] for x in terms), g1 / lo[j] + sum(x[1] for x in terms)


@lru_cache(maxsize=65536)
def observed_ratio(n, site, box, r, s):
    i, j = m.coordinates(n)[r]
    k, l = m.coordinates(n)[s]
    rt = ratio_table(n, site, box)
    if i != j and k != l:
        raw = inter(mul(rt[i][k], rt[j][l]), mul(rt[i][l], rt[j][k]))
    elif i == j and k != l:
        raw = inter(
            mul(rt[i][k], b_over_a(n, site, box, i, l, rt)),
            mul(rt[i][l], b_over_a(n, site, box, i, k, rt)),
        )
    elif i != j and k == l:
        # Reverse diagonal/offdiagonal expression.
        raw = inv(
            inter(
                mul(rt[k][i], b_over_a(n, site, box, k, j, rt)),
                mul(rt[k][j], b_over_a(n, site, box, k, i, rt)),
            )
        )
    else:
        lo, hi, g0, g1 = box_data(n, site, box)
        bi = (
            g0 + sum(lo[x] for x in range(n) if x != i),
            g1 + sum(hi[x] for x in range(n) if x != i),
        )
        bk = (
            g0 + sum(lo[x] for x in range(n) if x != k),
            g1 + sum(hi[x] for x in range(n) if x != k),
        )
        raw = mul(rt[i][k], mul(bi, inv(bk)))
    rr = m.intervals(n, site, box, "monotone")

    def mag(x):
        return x[0] if x[0] >= 0 else -x[1]

    ly = mag(rr[s])
    lx = mag(rr[r])
    e = m.RADIUS
    if lx <= e or ly <= e or raw[0] * ly <= e:
        return None
    return (raw[0] * ly - e) / (ly + e), (raw[1] * ly + e) / (ly - e)


def ratio_gap(n, site, hbox, dbox, rs):
    r, s = rs
    H = observed_ratio(n, -1, hbox, r, s)
    D = observed_ratio(n, site, dbox, r, s)
    if H is None or D is None:
        return None
    return max(D[0] - H[1], H[0] - D[1])


def float_response(n, site, p, idx):
    k = np.array([100 + 10 * (i % 4) for i in range(n)], float) * (1 + 0.03 * p[0])
    f = np.array([500 + 50 * (i % 3) for i in range(n)], float) * (1 + 0.1 * p[1])
    if site >= 0:
        k[site] *= 0.775 - 0.025 * p[3]
    a = k * f / (k + f)
    T = (80 + 10 * n) * (1 + 0.05 * p[2]) + a.sum()
    return np.array([0.2 * ((a[i] if i == j else 0) - a[i] * a[j] / T) for i, j in idx])


def propose_collision(n, site, rows):
    idx = [m.coordinates(n)[j] for j in m.bits(rows)]
    if not idx:
        return (Q(0),) * 3, (Q(0),) * 4, 0

    def diff(x):
        return float_response(n, -1, x[:3], idx) - float_response(n, site, x[3:7], idx)

    def con(x):
        d = diff(x)
        return np.concatenate((x[7] - d, x[7] + d))

    starts = [
        np.zeros(7),
        np.array([-1, -1, -1, 1, 1, 1, -1], float),
        np.array([1, 1, 1, -1, -1, -1, 1], float),
    ]
    for i, p in enumerate(starts):
        x = np.r_[p, max(abs(diff(p))) + 1e-6]
        result = minimize(
            lambda x: x[7],
            x,
            method="SLSQP",
            bounds=[(-1, 1)] * 7 + [(0, 100)],
            constraints={"type": "ineq", "fun": con},
            options={"maxiter": 200, "ftol": 1e-11},
        )
        q = tuple(
            Q(float(np.clip(v, -1, 1))).limit_denominator(1000000) for v in result.x[:7]
        )
        h, d = q[:3], q[3:]
        if m.collision(n, site, h, d, rows):
            return h, d, i + 1
    return None


def oracle(n, site, rows, budget=2047, maxdepth=20):
    if budget == 0:
        return dict(status="UNKNOWN", nodes=0, tree=["U"], proposals=0)
    # Root proof first; expensive float optimization only if root ambiguous.
    indices = tuple(m.bits(rows))
    pairs = tuple(combinations(indices, 2))
    H = m.intervals(n, -1, m.domain(-1), "monotone")
    D = m.intervals(n, site, m.domain(site), "monotone")
    for i in indices:
        g = m.gap(H[i], D[i])
        if g > 0:
            return dict(status="SEPARATED", nodes=1, tree=["S", i, str(g)], proposals=0)
    for rs in pairs:
        g = ratio_gap(n, site, m.domain(-1), m.domain(site), rs)
        if g is not None and g > 0:
            return dict(
                status="SEPARATED", nodes=1, tree=["R", *rs, str(g)], proposals=0
            )
    result = propose_collision(n, site, rows)
    if result is not None:
        h, d, attempts = result
        return dict(
            status="COLLISION",
            nodes=1,
            h=m.pack_point(h),
            d=m.pack_point(d),
            source="SLSQP_proposal_exact_check",
            proposals=attempts,
        )
    count = 0

    class Found(Exception):
        def __init__(self, h, d):
            self.h = h
            self.d = d

    def visit(hbox, dbox, depth):
        nonlocal count
        if count >= budget:
            return ["U"]
        count += 1
        H = m.intervals(n, -1, hbox, "monotone")
        D = m.intervals(n, site, dbox, "monotone")
        best = None
        for i in indices:
            g = m.gap(H[i], D[i])
            if g > 0 and (best is None or g > best[0]):
                best = (g, i)
        if best is not None:
            return ["S", best[1], str(best[0])]
        # Root and shallow ratio bounds are inexpensive; after depth 7
        # rely on interval subdivision. This is an exploratory resource rule.
        if depth <= 7:
            for rs in pairs:
                g = ratio_gap(n, site, hbox, dbox, rs)
                if g is not None and g > 0:
                    return ["R", *rs, str(g)]
        h, d = m.midpoint(hbox), m.midpoint(dbox)
        if m.collision(n, site, h, d, rows):
            raise Found(h, d)
        if depth >= maxdepth:
            return ["U"]
        width, _, _, side, i = max(
            (b - a, -side, -i, side, i)
            for side, box in enumerate((hbox, dbox))
            for i, (a, b) in enumerate(box)
        )
        if not width:
            return ["U"]
        l, r = m.split((hbox, dbox)[side], i)
        children = (
            [visit(l, dbox, depth + 1), visit(r, dbox, depth + 1)]
            if side == 0
            else [visit(hbox, l, depth + 1), visit(hbox, r, depth + 1)]
        )
        return ["B", side, i, *children]

    try:
        tree = visit(m.domain(-1), m.domain(site), 0)
    except Found as e:
        return dict(
            status="COLLISION",
            nodes=count,
            h=m.pack_point(e.h),
            d=m.pack_point(e.d),
            source="subbox_midpoint",
            proposals=3,
        )

    def complete(t):
        return t[0] in ("S", "R") or t[0] == "B" and complete(t[3]) and complete(t[4])

    return dict(
        status="SEPARATED" if complete(tree) else "UNKNOWN",
        nodes=count,
        tree=tree,
        proposals=3,
    )


def load_base(n):
    p = HERE / f"case_{n}.json"
    return (
        json.loads(p.read_text())
        if p.exists()
        else json.loads(gzip.decompress(p.with_suffix(".json.gz").read_bytes()))
    )


def proposal(n, cuts, objective, excluded, upper):
    # Float MILP is only a proposal generator. Do not use its lower bound/status
    # for the certified optimum; exact master and witness cuts alone do that.
    c = np.array(
        [1 if objective == "count" else g["cost"] for g in m.catalog(n)], float
    )
    A = []
    low = []
    high = []
    for cut in minimal(cuts):
        A.append([int(bool(cut & (1 << j))) for j in range(3 * n)])
        low.append(1)
        high.append(np.inf)
    for mask in excluded:
        # sum_{j selected}(1-x_j)+sum_{j unselected}x_j>=1.
        A.append([-1 if mask & (1 << j) else 1 for j in range(3 * n)])
        low.append(1 - mask.bit_count())
        high.append(np.inf)
    A.append(c)
    low.append(0)
    high.append(upper)
    res = milp(
        c,
        integrality=np.ones(3 * n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(A), low, high),
        options={"time_limit": 2.0},
    )
    if res.x is None:
        return None
    mask = sum(1 << j for j, x in enumerate(res.x) if x >= 0.5)
    if (
        mask in excluded
        or any(not mask & x for x in cuts)
        or m.cost(n, mask, objective) > upper
    ):
        return None
    return mask


def run(n):
    start = time.perf_counter()
    base = load_base(n)
    full = (1 << (3 * n)) - 1
    cuts = {w["cut"]: w for w in base["cuts"]}
    receipts = {}
    designs = {}
    stats = Counter()

    def evaluate(mask):
        if str(mask) in designs:
            return designs[str(mask)]
        rows = m.rows_for(n, mask)
        refs = []
        status = "SEPARATED"
        for site in range(n):
            key = f"{site}:{rows}"
            if key not in receipts:
                # An original exact cut immediately certifies a collision.
                w = next(
                    (
                        w
                        for w in cuts.values()
                        if w["site"] == site and not w["row_cut"] & rows
                    ),
                    None,
                )
                old = base["receipts"].get(f"monotone:2047:20:{site}:{rows}")
                t = time.perf_counter()
                if w is not None:
                    r = dict(
                        status="COLLISION",
                        nodes=0,
                        h=w["h"],
                        d=w["d"],
                        source="verified_cut",
                        proposals=0,
                    )
                elif old is not None and old["status"] != "UNKNOWN":
                    r = dict(
                        status=old["status"],
                        nodes=0,
                        base_receipt=f"monotone:2047:20:{site}:{rows}",
                        proposals=0,
                    )
                    if r["status"] == "COLLISION":
                        r.update(h=old["h"], d=old["d"])
                else:
                    r = oracle(n, site, rows)
                receipts[key] = dict(site=site, rows=rows, **r)
                stats[r["status"]] += 1
                stats["calls"] += 1
                stats["nodes"] += r["nodes"]
                stats["proposals"] += r["proposals"]
                stats["oracle_us"] += round((time.perf_counter() - t) * 1e6)
            r = receipts[key]
            refs.append(key)
            if r["status"] == "COLLISION":
                w = m.witness(n, site, m.vec(r["h"]), m.vec(r["d"]))
                m.need(not mask & w["cut"], "witness cut not violated")
                cuts.setdefault(w["cut"], w)
                status = "COLLISION"
                break
            if r["status"] == "UNKNOWN":
                status = "UNKNOWN"
        d = dict(mask=mask, status=status, receipts=refs)
        designs[str(mask)] = d
        return d

    for obj in ("count", "workload"):
        evaluate(base["optima"][obj]["mask"])
    search = {}
    for obj in ("count", "workload"):
        excluded = set()
        history = []
        for i in range(30):
            lower = master(n, cuts, obj)
            candidates = [
                d["mask"] for d in designs.values() if d["status"] == "SEPARATED"
            ]
            best = min(candidates, key=lambda z: (m.cost(n, z, obj), z))
            upper = m.cost(n, best, obj)
            if lower["value"] == upper:
                break
            candidate = lower.get("mask")
            if candidate is None or candidate in excluded:
                candidate = proposal(n, cuts, obj, excluded, upper - 1)
            if candidate is None:
                break
            d = evaluate(candidate)
            history.append(
                dict(
                    mask=candidate,
                    cost=m.cost(n, candidate, obj),
                    status=d["status"],
                    master_lower=lower["value"],
                )
            )
            print("refine", n, obj, i, history[-1], flush=True)
            excluded.add(candidate)
        search[obj] = history
    greedy = []
    # Reapply the original eight deletion orders under the refined oracle.
    for g in base["greedy"]:
        mask = full
        attempts = []
        before = stats.copy()
        t = time.perf_counter()
        for j in g["order"]:
            c = mask & ~(1 << j)
            res = evaluate(c)
            attempts.append([j, c, res["status"]])
            if res["status"] == "SEPARATED":
                mask = c
        greedy.append(
            dict(
                index=g["index"],
                order=g["order"],
                mask=mask,
                count=m.cost(n, mask, "count"),
                workload=m.cost(n, mask, "workload"),
                attempts=attempts,
                new_calls=stats["calls"] - before["calls"],
                seconds=time.perf_counter() - t,
            )
        )
        print(
            "refined greedy",
            n,
            g["index"],
            greedy[-1]["count"],
            greedy[-1]["workload"],
            flush=True,
        )
    optimum = {}
    for obj in ("count", "workload"):
        lower = master(n, cuts, obj)
        best = min(
            (d["mask"] for d in designs.values() if d["status"] == "SEPARATED"),
            key=lambda z: (m.cost(n, z, obj), z),
        )
        upper = m.cost(n, best, obj)
        m.need(lower["value"] <= upper, "invalid gap")
        optimum[obj] = dict(
            status="OPTIMAL" if lower["value"] == upper else "BOUNDED",
            lower=lower["value"],
            upper=upper,
            mask=best,
            groups=[m.catalog(n)[i]["name"] for i in m.bits(best)],
            master=lower,
        )
    write(
        f"refined_{n}.json",
        dict(
            n=n,
            base_sha256=hashlib.sha256(
                json.dumps(base, sort_keys=True).encode()
            ).hexdigest(),
            cuts=list(cuts.values()),
            receipts=receipts,
            designs=designs,
            search=search,
            greedy=greedy,
            optima=optimum,
            timing=dict(
                total_seconds=time.perf_counter() - start,
                peak_rss_raw=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                **stats,
            ),
        ),
    )
    print("REFINED", n, optimum, stats, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--size", type=int, choices=(3, 5, 8), required=True)
    run(p.parse_args().size)
