"""Independent exact stiffness assembly, enclosure, witness and design replay."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, ceil, sqrt
from collections import Counter
from pathlib import Path
import gzip, json, sys
from scipy.stats import norm
from research.stage44b6 import independent as v

P = Path(__file__).resolve().parent
LEG = ("truss", "frame")
FRESH = ("warren", "two_bay")
SITES = {
    "truss": (1, 3, 4),
    "frame": (0, 1, 2),
    "warren": (2, 4, 5),
    "two_bay": (0, 3, 4),
}


def need(x, msg):
    if not x:
        raise ValueError(msg)


def dot(a, b):
    return v.dot(a, b)


def mv(A, x):
    return v.mv(A, x)


def mm(A, B):
    return v.prod(A, B)


def add(*a):
    return v.add(*a)


def mul(A, s):
    return v.mul(A, s)


def vsum(*a):
    return tuple(sum(x) for x in zip(*a))


def dof(t):
    return 2 if t in ("truss", "warren") else 3


def ns(t):
    return 4 if t in LEG else 5 if t == "warren" else 6


def root(t, j):
    return ((Q(-1), Q(1)),) * (3 if j == -1 else 4)


@lru_cache(None)
def elements(t):
    if t in LEG:
        return v.elements(t)
    d = dof(t)
    N = ns(t)
    n = d * N
    if t == "warren":
        xy = ((0, 0), (6, 0), (3, 0), (0, 4), (6, 4))
        edges = ((0, 2), (2, 1), (0, 3), (1, 4), (3, 4), (2, 3), (2, 4))
    else:
        xy = ((0, 0), (2, 0), (5, 0), (0, 2), (2, 2), (5, 2))
        edges = ((0, 3), (1, 4), (2, 5), (3, 4), (4, 5))
    out = []
    for j, (a, b) in enumerate(edges):
        dx = xy[b][0] - xy[a][0]
        dy = xy[b][1] - xy[a][1]
        if d == 2:
            M = tuple(
                tuple(Q(135 + 13 * j, dx * dx + dy * dy) * x * y for y in (dx, dy))
                for x in (dx, dy)
            )
            L = tuple(
                tuple(
                    M[i % 2][k % 2] * (1 if i // 2 == k // 2 else -1) for k in range(4)
                )
                for i in range(4)
            )
        else:
            ell = Q(abs(dx) + abs(dy))
            EA = Q(310 + 30 * j)
            EI = Q(52 + 7 * j)
            A = EA / ell
            B = 12 * EI / ell**3
            C = 6 * EI / ell**2
            D = 4 * EI / ell
            E = 2 * EI / ell
            L = (
                (A, 0, 0, -A, 0, 0),
                (0, B, C, 0, -B, C),
                (0, C, D, 0, -C, E),
                (-A, 0, 0, A, 0, 0),
                (0, -B, -C, 0, B, -C),
                (0, C, E, 0, -C, D),
            )
            c, s = dx / ell, dy / ell
            T = (
                (c, s, 0, 0, 0, 0),
                (-s, c, 0, 0, 0, 0),
                (0, 0, 1, 0, 0, 0),
                (0, 0, 0, c, s, 0),
                (0, 0, 0, -s, c, 0),
                (0, 0, 0, 0, 0, 1),
            )
            L = mm(tuple(zip(*T)), mm(L, T))
        ids = tuple(d * i + k for i in (a, b) for k in range(d))
        K = [list(r) for r in v.zero(n)]
        for i, r in enumerate(ids):
            for k, c in enumerate(ids):
                K[r][c] += L[i][k]
        out.append(tuple(map(tuple, K)))
    H = tuple(
        tuple(
            Q(210 + 45 * (i // d)) if i == j and i % d == 0 and i // d < 3 else Q(0)
            for j in range(n)
        )
        for i in range(n)
    )
    V = tuple(
        tuple(
            Q(310 - 35 * (i // d)) if i == j and i % d == 1 and i // d < 3 else Q(0)
            for j in range(n)
        )
        for i in range(n)
    )
    F = tuple(
        tuple(
            Q(75 + 15 * (i // d))
            if i == j and d == 3 and i % d == 2 and i // d < 3
            else Q(0)
            for j in range(n)
        )
        for i in range(n)
    )
    f1 = tuple(
        Q(1) if i == 3 * d else -Q(1, 3) if i == (N - 1) * d + 1 else Q(0)
        for i in range(n)
    )
    f2 = tuple(
        Q(1, 4) if i == 3 * d else -Q(3, 2) if i == (N - 1) * d + 1 else Q(0)
        for i in range(n)
    )
    rows = tuple(
        (l, i, k) for l in (0, 1) for i in range(N) for k in range(2 if i < 3 else d)
    )
    return out, H, V, F, rows, (f1, f2)


def K(t, j, p):
    if t in LEG:
        return v.K(t, j, p)
    el, H, V, F, _, _ = elements(t)
    a, b, c = p[:3]
    d = p[3] if j >= 0 else Q(0)
    return add(
        *(
            mul(M, 1 + a / 25 - (Q(9, 40) + d / 40 if k == j else 0))
            for k, M in enumerate(el)
        ),
        mul(H, 1 + 3 * b / 25),
        mul(V, 1 + 3 * c / 25),
        F,
    )


def readings(t, u):
    return tuple(1000 * u[l][dof(t) * i + k] for l, i, k in elements(t)[4])


@lru_cache(maxsize=65536)
def response(t, j, p):
    A = K(t, j, p)
    return readings(t, [v.solve(A, f) for f in elements(t)[5]])


def relative(t, j, box):
    # Independent coefficient endpoint ratio: each PSD constituent, including damaged member.
    alpha = Q(3, 100) if t in LEG else Q(1, 25)
    beta = Q(1, 10) if t in LEG else Q(3, 25)
    a, b = box[0]
    c, d = box[1]
    e, f = box[2]
    pairs = [
        (1 + alpha * a, 1 + alpha * b),
        (1 + beta * c, 1 + beta * d),
        (1 + beta * e, 1 + beta * f),
        (Q(1), Q(1)),
    ]
    if j >= 0:
        l, u = box[3]
        pairs.append(
            (1 + alpha * a - Q(9, 40) - u / 40, 1 + alpha * b - Q(9, 40) - l / 40)
        )
    need(all(a > 0 for a, b in pairs), "nonpositive stiffness coefficient")
    return max((b - a) / (b + a) for a, b in pairs)


def sqrtup(x):
    need(x >= 0, "negative energy")
    if not x:
        return Q(0)
    den = 10**12
    n = (x.numerator * den**2 + x.denominator - 1) // x.denominator
    z = Q(isqrt(n) + 1, den)
    need(z * z >= x, "bad outward sqrt")
    return z


@lru_cache(maxsize=8192)
def enclosure(t, j, box):
    c = tuple((a + b) / 2 for a, b in box)
    A = K(t, j, c)
    R = v.inverse(A)
    B = []
    for i, (a, b) in enumerate(box):
        l = list(c)
        h = list(c)
        l[i] = a
        h[i] = b
        B.append(
            mm(R, mul(add(K(t, j, tuple(h)), mul(K(t, j, tuple(l)), -1)), Q(1, 2)))
        )
    U = add(*(tuple(tuple(abs(x) for x in r) for r in M) for M in B))
    q = max(sum(r) for r in U)
    rho = relative(t, j, box)
    need(0 <= rho < 1, "energy contraction")
    fac = rho**3 / (1 - rho)
    u = tuple(v.solve(A, f) for f in elements(t)[5])
    # Quadratic polynomial obtained by multiplying the full formal affine matrix twice.
    linear = [readings(t, [tuple(-z for z in mv(M, x)) for x in u]) for M in B]
    quadratic = {}
    for i, M in enumerate(B):
        for k, N in enumerate(B):
            key = tuple(sorted((i, k)))
            x = readings(t, [mv(M, mv(N, z)) for z in u])
            quadratic[key] = vsum(quadratic[key], x) if key in quadratic else x
    diag = [quadratic[i, i] for i in range(len(B))]
    center = vsum(readings(t, u), *(tuple(z / 2 for z in x) for x in diag))
    G = (
        tuple(linear)
        + tuple(tuple(z / 2 for z in x) for x in diag)
        + tuple(quadratic[i, k] for i in range(len(B)) for k in range(i + 1, len(B)))
    )
    comp = []
    for x in u:
        rhs = tuple(map(abs, x))
        for _ in range(3):
            rhs = mv(U, rhs)
        if q >= 1:
            comp.append(None)
            continue
        z = (max(rhs) / (1 - q),) * len(x)
        for _ in range(8):
            z = tuple(min(a, b) for a, b in zip(z, vsum(rhs, mv(U, z))))
        need(
            all(a >= b for a, b in zip(z, vsum(rhs, mv(U, z)))), "invalid supersolution"
        )
        comp.append(z)
    energy = tuple(dot(f, x) for f, x in zip(elements(t)[5], u))
    rr = []
    for l, i, k in elements(t)[4]:
        a = dof(t) * i + k
        w = sqrtup(R[a][a] * energy[l]) * fac
        rr.append(1000 * (min(w, comp[l][a]) if comp[l] is not None else w))
    return center, G, tuple(rr), R, energy, fac, tuple(comp)


def error(t, p, w, idx, f="bounded"):
    if t in LEG:
        return v.error(t, p, w, idx, f)
    raw = []
    for i in idx:
        l = elements(t)[4][i][0]
        a = Q(3 + l, 100)
        c = Q(-1 if l == 0 else 2, 100)
        raw.append(
            (
                c,
                ()
                if p == "independent"
                else tuple((a - Q(1, 100)) * w if k == l else Q(0) for k in (0, 1)),
                -(a if p == "independent" else Q(1, 100)) * w,
                (a if p == "independent" else Q(1, 100)) * w,
            )
        )
    if f == "gaussian":
        cols = [j for j in range(len(raw[0][1])) if any(r[1][j] for r in raw)]
        k = len(idx) + len(cols)
        factor = Q(ceil(norm.isf(0.05 / (2 * k)) / sqrt(3) * 10**12), 10**12)
        raw = [
            (c, tuple(g[j] * factor for j in cols), a * factor, b * factor)
            for c, g, a, b in raw
        ]
    return tuple(raw)


def bounds(t, j, box, idx, e, w):
    c, G, r, R, energy, fac, comp = enclosure(t, j, box)
    z = dot(tuple(c[i] for i in idx), w)
    g = sum(abs(dot(tuple(x[i] for i in idx), w)) for x in G)
    tails = []
    for l, eng in enumerate(energy):
        adj = [Q(0)] * len(R)
        for x, i in zip(w, idx):
            ll, n, k = elements(t)[4][i]
            if ll == l:
                adj[dof(t) * n + k] += 1000 * x
        tail = sqrtup(dot(adj, mv(R, adj)) * eng) * fac
        if comp[l] is not None:
            tail = min(tail, dot(tuple(map(abs, adj)), comp[l]))
        tails.append(tail)
    tail = min(sum(tails), sum(abs(x) * r[i] for x, i in zip(w, idx)))
    lo, hi = v.support(e, w)
    return z - g - tail + lo, z + g + tail + hi


def verify(t, h, d, idx, eh, ed, r, y=None):
    need(type(r["nodes"]) is int and 1 <= r["nodes"] <= 511, "budget")
    seen = 0

    def walk(tree, hb, db, depth):
        nonlocal seen
        kind = tree["kind"]
        need(depth <= 20, "depth")
        if kind != "unknown":
            seen += 1
        if kind == "collision":
            need(depth == 0, "witness root")
            ph = v.qv(tree["ph"], len(hb))
            pd = v.qv(tree["pd"], len(db))
            need(
                all(a <= x <= b for x, (a, b) in zip(ph, hb))
                and all(a <= x <= b for x, (a, b) in zip(pd, db)),
                "invalid witness point",
            )
            zh = v.offset(eh, tree["zh"])
            zd = v.offset(ed, tree["zd"])
            a = response(t, h, ph)
            b = tuple(y) if d is None else tuple(response(t, d, pd)[i] for i in idx)
            obs = v.qv(tree["reading"], len(idx))
            need(
                all(
                    l <= x - a[i] - c <= u and l2 <= x - b[k] - c2 <= u2
                    for k, (x, i, c, c2, (_, _, l, u), (_, _, l2, u2)) in enumerate(
                        zip(obs, idx, zh, zd, eh, ed)
                    )
                ),
                "bad collision",
            )
            return "COLLISION"
        if kind == "separated":
            w = v.qv(tree["w"], len(idx))
            need(any(w), "zero direction")
            lo, _ = bounds(t, h, hb, idx, eh, w)
            hi = dot(y, w) if d is None else bounds(t, d, db, idx, ed, w)[1]
            need(lo > hi and lo - hi == Q(tree["gap"]), "bad separation")
            return "SEPARATED"
        if kind == "unknown":
            return "UNKNOWN"
        need(
            kind == "split"
            and tree["side"] in ("h", "d")
            and len(tree["children"]) == 2,
            "bad tree",
        )
        side = tree["side"]
        box = hb if side == "h" else db
        i = tree["i"]
        need(type(i) is int and 0 <= i < len(box), "split index")
        a, b = box[i]
        need(a < b, "split")
        c = (a + b) / 2
        states = []
        for child, z in zip(tree["children"], ((a, c), (c, b))):
            B = box[:i] + (z,) + box[i + 1 :]
            states.append(
                walk(
                    child, B if side == "h" else hb, B if side == "d" else db, depth + 1
                )
            )
        return "SEPARATED" if all(x == "SEPARATED" for x in states) else "UNKNOWN"

    s = walk(r["tree"], root(t, h), () if d is None else root(t, d), 0)
    need(s == r["status"] and seen <= r["nodes"], "wrong status")
    return s


def subset(t, name):
    if t in LEG:
        return v.subset(t, name)
    rows = elements(t)[4]
    if name == "sparse":
        return tuple(
            i for i, (l, n, k) in enumerate(rows) if l == 0 and n == 3 and k < 2
        )
    if name == "distributed":
        return tuple(i for i, (l, n, k) in enumerate(rows) if l == 0 and n >= 3)
    if name == "full":
        return tuple(range(len(rows)))
    raise ValueError(name)


def maskrows(t, mask):
    return tuple(
        i for i, (l, n, k) in enumerate(elements(t)[4]) if mask >> (ns(t) * l + n) & 1
    )


def cost(t, mask, obj):
    return sum(
        1 if obj == "count" else 2 + (i >= ns(t))
        for i in range(2 * ns(t))
        if mask >> i & 1
    )


def cut(t, r):
    x = r["tree"]
    e = error(t, r["profile"], Q(r["width"]), subset(t, "full"))
    h = response(t, -1, v.qv(x["ph"], 3))
    d = response(t, r["site"], v.qv(x["pd"], 4))
    zh = v.offset(e, x["zh"])
    zd = v.offset(e, x["zd"])
    diff = [
        i
        for i, (a, b, c, f, (_, _, lo, hi)) in enumerate(zip(h, d, zh, zd, e))
        if abs(a + c - b - f) > hi - lo
    ]
    need(not set(diff) & set(r["rows"]), "cut intersects witness")
    return sum(
        1 << g
        for g in {ns(t) * elements(t)[4][i][0] + elements(t)[4][i][1] for i in diff}
    )


def read(name):
    with gzip.open(P / name, "rt") as f:
        return json.load(f)


def pair_replay(t, data):
    rec = data["records"]
    count = Counter()
    seen = set()
    bc = Counter()
    bs = set()
    ds = set()
    cuts = 0
    for r in rec:
        j, p, w, idx = r["site"], r["profile"], Q(r["width"]), tuple(r["rows"])
        key = (j, p, w, idx)
        need(
            key not in seen
            and j in SITES[t]
            and p in ("independent", "common")
            and w in (Q(1, 2), Q(1))
            and len(set(idx)) == len(idx)
            and all(type(i) is int and 0 <= i < len(elements(t)[4]) for i in idx),
            "bad query",
        )
        seen.add(key)
        e = error(t, p, w, idx)
        count[verify(t, -1, j, idx, e, e, r)] += 1
    for b in data["benchmark"]:
        p, w, j, name = b["profile"], Q(b["width"]), b["site"], b["design"]
        key = (p, w, j, name)
        need(key not in bs, "duplicate benchmark")
        bs.add(key)
        r = rec[b["receipt"]]
        need(
            (r["profile"], Q(r["width"]), r["site"], tuple(r["rows"]))
            == (p, w, j, subset(t, name)),
            "bad benchmark",
        )
        bc[r["status"]] += 1
    need(
        bs
        == set(
            product(
                ("independent", "common"),
                (Q(1, 2), Q(1)),
                SITES[t],
                ("sparse", "distributed", "full"),
            )
        ),
        "missing benchmark",
    )
    for r in data["designs"]:
        p, obj = r["profile"], r["objective"]
        need((p, obj) not in ds, "duplicate objective")
        ds.add((p, obj))
        cc = set()
        for x in r["cuts"]:
            z = rec[x["receipt"]]
            need(
                z["profile"] == p
                and z["width"] == "1"
                and z["status"] == "COLLISION"
                and cut(t, z) == x["mask"],
                "invalid cut",
            )
            cc.add(x["mask"])
            cuts += 1
        poss = [a for a in range(1 << (2 * ns(t))) if all(a & c for c in cc)]
        lo = min((cost(t, a, obj) for a in poss), default=None)
        need(lo == r["lower"], "lower")
        u = r["upper_mask"]
        hi = None
        if u is not None:
            hi = cost(t, u, obj)
            need(u in poss and len(r["upper_receipts"]) == 3, "upper")
            ss = set()
            for i in r["upper_receipts"]:
                x = rec[i]
                need(
                    x["profile"] == p
                    and x["width"] == "1"
                    and x["status"] == "SEPARATED"
                    and tuple(x["rows"]) == maskrows(t, u),
                    "bad upper",
                )
                ss.add(x["site"])
            need(ss == set(SITES[t]), "sites")
        else:
            need(not r["upper_receipts"], "missing upper")
        need(
            hi == r["upper"] and len(r["attempted"]) <= (256 if t in LEG else 96),
            "budget",
        )
        need(
            r["status"]
            == (
                "IMPOSSIBLE"
                if not poss
                else "OPTIMAL"
                if hi is not None and hi == lo
                else "BOUNDED"
                if hi is not None
                else "UNKNOWN"
            ),
            "status",
        )
    need(
        ds == set(product(("independent", "common"), ("count", "workload"))),
        "objectives",
    )
    return dict(
        records=len(rec),
        statuses=dict(count),
        benchmark=dict(bc),
        cuts=cuts,
        mask_objectives=len(ds) * (1 << (2 * ns(t))),
    )


def episode_replay(t, ep):
    p, f, j = ep["profile"], ep["family"], ep["site"]
    par = v.qv(ep["params"], len(root(t, j)))
    truth = response(t, j, par)
    need(truth == tuple(map(Q, ep["truth"])), "truth mismatch")
    y = tuple(map(Q, ep["observed"]))
    e = error(t, p, Q(1), subset(t, "full"))
    if f == "bounded":
        off = v.offset(e, ep["latent"])
        r = v.qv(ep["residual"], len(e))
        need(
            all(a <= x <= b for x, (_, _, a, b) in zip(r, e))
            and tuple(a + b + c for a, b, c in zip(truth, off, r)) == y,
            "noise mismatch",
        )
    else:
        for a, b, (c, g, _, _), r in zip(y, truth, e, ep["residual"]):
            need(
                abs(
                    float(a - b)
                    - float(c)
                    - sum(float(x) * float(z) for x, z in zip(g, ep["latent"]))
                    - float(r)
                )
                <= 5.001e-10,
                "Gaussian mismatch",
            )
    expected = {("sparse", "0"), ("full", "0")} | (
        {("full", "1/50")} if ep["episode"] < 2 else set()
    )
    need(
        {(o["design"], o["shift"]) for o in ep["outputs"]} == expected
        and len(ep["outputs"]) == len(expected),
        "acquisition scope",
    )
    count = Counter()
    valid = 0
    for o in ep["outputs"]:
        idx = subset(t, o["design"])
        need(idx == tuple(o["rows"]), "rows")
        obs = tuple(y[i] + Q(o["shift"]) for i in idx)
        E = error(t, p, Q(1), idx, f)
        point = ((Q(0), (), Q(0), Q(0)),) * len(idx)
        r = o["methods"]["CID"]
        poss = []
        compat = []
        need(
            [x["site"] for x in r["receipts"]] == list((-1,) + SITES[t]), "class scope"
        )
        for x in r["receipts"]:
            s = verify(t, x["site"], None, idx, E, point, x, obs)
            count[s] += 1
            if s != "SEPARATED":
                poss.append(x["site"])
            if s == "COLLISION":
                compat.append(x["site"])
        labels = {int(x >= 0) for x in poss}
        issue = next(iter(labels)) if compat and len(labels) == 1 else None
        need(
            r["site_support"] == poss
            and r["compatible"] == compat
            and r["issued"] == r["forced"] == issue
            and r["rejected"] == (not poss)
            and r["unknown"] == sum(x["status"] == "UNKNOWN" for x in r["receipts"]),
            "decision",
        )
        inside = v.inside(E, tuple(a - truth[i] for a, i in zip(obs, idx)))
        valid += inside
        if ep["stratum"] != "outside" and inside:
            need(
                j in poss and (issue is None or issue == int(j >= 0)),
                "conditional guarantee",
            )
        held = [i for i in range(len(truth)) if i not in idx]
        en = [enclosure(t, j, root(t, j))[:3] for j in poss]
        want = (
            [
                [
                    float(
                        min(c[i] - sum(abs(g[i]) for g in G) - r[i] for c, G, r in en)
                    ),
                    float(
                        max(c[i] + sum(abs(g[i]) for g in G) + r[i] for c, G, r in en)
                    ),
                ]
                for i in held
            ]
            if en
            else None
        )
        need(r["held_interval"] == want, "heldout interval")
    return count, valid


def main(t):
    el, H, V, F, _, _ = elements(t)
    a = Q(72, 100) if t in LEG else Q(71, 100)
    b = Q(9, 10) if t in LEG else Q(22, 25)
    v.ldl(add(*(mul(x, a) for x in el), mul(H, b), mul(V, b), F))
    prefix = "recovery" if t in LEG else "fresh"
    pair = pair_replay(t, read(f"{prefix}_pairs_{t}.json.gz"))
    print(t, "pair replay", pair, flush=True)
    count = Counter()
    episodes = 0
    valid = 0
    for p, f in product(("independent", "common"), ("bounded", "gaussian")):
        eps = read(f"{prefix}_obs_{t}_{p}_{f}.json.gz")["episodes"]
        need(
            len(eps) == 12 and [e["episode"] for e in eps] == list(range(12)),
            "episode scope",
        )
        for e in eps:
            need((e["topology"], e["profile"], e["family"]) == (t, p, f), "identity")
            c, n = episode_replay(t, e)
            count.update(c)
            valid += n
            episodes += 1
        print(t, p, f, "replayed", flush=True)
    out = dict(
        topology=t,
        pair=pair,
        episodes=episodes,
        observation_receipts=dict(count),
        support_inside=valid,
    )
    (P / f"independent_{t}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1])
