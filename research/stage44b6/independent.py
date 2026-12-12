"""Independent exact FE assembly, LDL solve, support and certificate replay."""

from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from itertools import product
from collections import Counter
from math import ceil, sqrt
import gzip, json, sys
from scipy.stats import norm

P = Path(__file__).resolve().parent
SITES = {"truss": (1, 3, 4), "frame": (0, 1, 2)}
PROFILES = ("independent", "common")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def mv(a, x):
    return tuple(dot(r, x) for r in a)


def prod(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b)) for r in a)


def unit(n, j):
    return tuple(Q(i == j) for i in range(n))


def qv(x, n):
    need(
        isinstance(x, (list, tuple))
        and len(x) == n
        and all(type(v) in (str, int, Q) for v in x),
        "invalid vector",
    )
    return tuple(map(Q, x))


def add(*xs):
    return tuple(tuple(sum(v) for v in zip(*rows)) for rows in zip(*xs))


def mul(A, c):
    return tuple(tuple(x * c for x in r) for r in A)


def zero(n):
    return tuple((Q(0),) * n for _ in range(n))


@lru_cache(None)
def elements(t):
    need(t in SITES, "unknown model")
    d = 2 if t == "truss" else 3
    n = 4 * d
    xy = (
        ((0, 0), (3, 0), (0, 4), (3, 4)) if d == 2 else ((0, 0), (2, 0), (0, 2), (2, 2))
    )
    edges = (
        ((0, 1), (0, 2), (1, 3), (2, 3), (0, 3), (1, 2))
        if d == 2
        else ((0, 2), (2, 3), (1, 3))
    )
    out = []
    for j, (a, b) in enumerate(edges):
        dx = xy[b][0] - xy[a][0]
        dy = xy[b][1] - xy[a][1]
        if d == 2:
            M = tuple(
                tuple(Q(100 + 10 * j, dx * dx + dy * dy) * x * y for y in (dx, dy))
                for x in (dx, dy)
            )
            local = tuple(
                tuple(
                    M[i % 2][k % 2] * (1 if i // 2 == k // 2 else -1) for k in range(4)
                )
                for i in range(4)
            )
        else:
            L = Q(2)
            EA = Q(240 + 20 * j)
            EI = Q(36 + 4 * j)
            A = EA / L
            B = 12 * EI / L**3
            C = 6 * EI / L**2
            D = 4 * EI / L
            E = 2 * EI / L
            local = (
                (A, 0, 0, -A, 0, 0),
                (0, B, C, 0, -B, C),
                (0, C, D, 0, -C, E),
                (-A, 0, 0, A, 0, 0),
                (0, -B, -C, 0, B, -C),
                (0, C, E, 0, -C, D),
            )
            c, s = Q(dx, 2), Q(dy, 2)
            T = (
                (c, s, 0, 0, 0, 0),
                (-s, c, 0, 0, 0, 0),
                (0, 0, 1, 0, 0, 0),
                (0, 0, 0, c, s, 0),
                (0, 0, 0, -s, c, 0),
                (0, 0, 0, 0, 0, 1),
            )
            local = prod(tuple(zip(*T)), prod(local, T))
        ids = tuple(d * i + k for i in (a, b) for k in range(d))
        K = [list(r) for r in zero(n)]
        for i, r in enumerate(ids):
            for k, c in enumerate(ids):
                K[r][c] += local[i][k]
        out.append(tuple(map(tuple, K)))
    H = tuple(
        tuple(Q(180 if i == j and i in (0, d) else 0) for j in range(n))
        for i in range(n)
    )
    V = tuple(
        tuple(Q(240 if i == j and i in (1, d + 1) else 0) for j in range(n))
        for i in range(n)
    )
    F = tuple(
        tuple(Q(60 if d == 3 and i == j and i in (2, d + 2) else 0) for j in range(n))
        for i in range(n)
    )
    rows = tuple(
        (l, i, k) for l in (0, 1) for i in range(4) for k in range(2 if i < 2 else d)
    )
    loads = (unit(n, 3 * d), tuple(-x for x in unit(n, 2 * d + 1)))
    return out, H, V, F, rows, loads


def ldl(A):
    n = len(A)
    L = [[Q(i == j) for j in range(n)] for i in range(n)]
    D = []
    for i in range(n):
        p = A[i][i] - sum(L[i][k] ** 2 * D[k] for k in range(i))
        need(p > 0, "nonpositive pivot")
        D.append(p)
        for j in range(i + 1, n):
            L[j][i] = (A[j][i] - sum(L[j][k] * L[i][k] * D[k] for k in range(i))) / p
    return L, D


def solve(A, f):
    L, D = ldl(A)
    n = len(f)
    v = []
    for i in range(n):
        v.append(f[i] - sum(L[i][j] * v[j] for j in range(i)))
    w = [x / d for x, d in zip(v, D)]
    u = [Q(0)] * n
    for i in range(n - 1, -1, -1):
        u[i] = w[i] - sum(L[j][i] * u[j] for j in range(i + 1, n))
    need(mv(A, u) == tuple(f), "equilibrium failure")
    return tuple(u)


def inverse(A):
    return tuple(zip(*(solve(A, unit(len(A), i)) for i in range(len(A)))))


def root(t, j):
    need(j == -1 or j in SITES[t], "site")
    return ((Q(-1), Q(1)),) * (3 if j == -1 else 4)


def K(t, j, p):
    el, H, V, F, _, _ = elements(t)
    a, b, c = p[:3]
    d = p[3] if j >= 0 else Q(0)
    return add(
        *(
            mul(M, 1 + Q(3, 100) * a - (Q(9, 40) + Q(1, 40) * d if k == j else 0))
            for k, M in enumerate(el)
        ),
        mul(H, 1 + b / 10),
        mul(V, 1 + c / 10),
        F,
    )


def readings(t, U):
    d = 2 if t == "truss" else 3
    return tuple(1000 * U[l][d * i + k] for l, i, k in elements(t)[4])


@lru_cache(maxsize=32768)
def response(t, j, p):
    A = K(t, j, p)
    return readings(t, [solve(A, f) for f in elements(t)[5]])


@lru_cache(maxsize=2048)
def enclosure(t, j, box):
    c = tuple((a + b) / 2 for a, b in box)
    A = K(t, j, c)
    R = inverse(A)
    # Derive each affine half-range directly from two physical endpoint matrices.
    T = []
    for k, (lo, hi) in enumerate(box):
        l = list(c)
        h = list(c)
        l[k] = lo
        h[k] = hi
        T.append(mul(add(K(t, j, tuple(h)), mul(K(t, j, tuple(l)), -1)), Q(1, 2)))
    V = [prod(R, M) for M in T]
    U = add(*(tuple(tuple(abs(x) for x in row) for row in M) for M in V))
    q = max(sum(r) for r in U)
    if q >= 1:
        return None
    u = [solve(A, f) for f in elements(t)[5]]
    g = [readings(t, [tuple(-x for x in mv(M, b)) for b in u]) for M in V]
    rem = []
    for b in u:
        x = tuple(map(abs, b))
        v = mv(U, mv(U, x))
        rem.append(max(v) / (1 - q))
    return (
        readings(t, u),
        tuple(g),
        tuple(1000 * rem[l] for l, _, _ in elements(t)[4]),
        q,
    )


def subset(t, name):
    rows = elements(t)[4]
    if name == "sparse":
        return tuple(
            i for i, (l, n, k) in enumerate(rows) if l == 0 and n == 3 and k < 2
        )
    if name == "distributed":
        return tuple(i for i, (l, n, k) in enumerate(rows) if l == 0 and n >= 2)
    if name == "full":
        return tuple(range(len(rows)))
    raise ValueError("design")


def maskrows(t, mask):
    need(type(mask) is int and 0 <= mask < 256, "mask")
    return tuple(
        i for i, (l, n, k) in enumerate(elements(t)[4]) if mask >> (4 * l + n) & 1
    )


def cost(mask, obj):
    return sum(
        (1 if obj == "count" else 2 + (i >= 4)) for i in range(8) if mask >> i & 1
    )


def error(t, p, width, idx, f="bounded"):
    need(p in PROFILES and f in ("bounded", "gaussian"), "error model")
    raw = []
    for i in idx:
        l = elements(t)[4][i][0]
        A = Q(4 + l, 100)
        raw.append(
            (
                Q(1, 100),
                ()
                if p == "independent"
                else tuple((A - Q(1, 100)) * width if k == l else Q(0) for k in (0, 1)),
                -(A if p == "independent" else Q(1, 100)) * width,
                (A if p == "independent" else Q(1, 100)) * width,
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


def support(e, w):
    if not e:
        return Q(0), Q(0)
    v = []
    for z in product((-1, 1), repeat=len(e[0][1])):
        v.append(sum(x * (c + dot(g, z)) for x, (c, g, a, b) in zip(w, e)))
    return min(v) + sum(min(x * a, x * b) for x, (c, g, a, b) in zip(w, e)), max(
        v
    ) + sum(max(x * a, x * b) for x, (c, g, a, b) in zip(w, e))


def offset(e, z, k=None):
    z = qv(z, len(e[0][1]) if e else k if k is not None else len(z))
    need(all(abs(x) <= 1 for x in z), "latent range")
    return tuple(c + dot(g, z) for c, g, a, b in e)


def outer_bounds(t, j, box, idx, e, w):
    enc = enclosure(t, j, box)
    need(enc is not None, "no enclosure")
    c, G, r, _ = enc
    v = dot(tuple(c[i] for i in idx), w)
    rad = sum(abs(dot(tuple(g[i] for i in idx), w)) for g in G) + sum(
        abs(x) * r[i] for i, x in zip(idx, w)
    )
    lo, hi = support(e, w)
    return v - rad + lo, v + rad + hi


def verify(t, h, d, idx, eh, ed, r, y=None):
    need(type(r["nodes"]) is int and 1 <= r["nodes"] <= 15, "node budget")
    seen = 0
    leaves = 0

    def walk(tree, hb, db, depth):
        nonlocal seen, leaves
        kind = tree["kind"]
        if kind != "unknown":
            seen += 1
        need(depth <= 4, "depth")
        if kind == "collision":
            need(depth == 0, "collision must be global witness")
            ph = qv(tree["ph"], len(hb))
            pd = qv(tree["pd"], len(db))
            need(
                all(a <= x <= b for x, (a, b) in zip(ph, hb))
                and all(a <= x <= b for x, (a, b) in zip(pd, db)),
                "outside original model",
            )
            zh = offset(eh, tree["zh"])
            zd = offset(ed, tree["zd"])
            a = response(t, h, ph)
            b = tuple(y) if d is None else tuple(response(t, d, pd)[i] for i in idx)
            obs = qv(tree["reading"], len(idx))
            need(
                all(
                    l <= v - a[i] - c <= u and l2 <= v - b[k] - c2 <= u2
                    for k, (v, i, c, c2, (_, _, l, u), (_, _, l2, u2)) in enumerate(
                        zip(obs, idx, zh, zd, eh, ed)
                    )
                ),
                "invalid original witness",
            )
            leaves += 1
            return "COLLISION"
        if kind == "separated":
            w = qv(tree["w"], len(idx))
            need(any(w), "zero direction")
            lo, _ = outer_bounds(t, h, hb, idx, eh, w)
            hi = dot(y, w) if d is None else outer_bounds(t, d, db, idx, ed, w)[1]
            need(lo - hi == Q(tree["gap"]) and lo > hi, "false enclosure certificate")
            leaves += 1
            return "SEPARATED"
        if kind == "unknown":
            leaves += 1
            return "UNKNOWN"
        need(
            kind == "split"
            and tree["side"] in ("h", "d")
            and len(tree["children"]) == 2,
            "bad split",
        )
        side = tree["side"]
        box = hb if side == "h" else db
        i = tree["i"]
        need(type(i) is int and 0 <= i < len(box), "bad split axis")
        a, b = box[i]
        c = (a + b) / 2
        need(a < b, "degenerate split")
        states = []
        for child, sub in zip(tree["children"], ((a, c), (c, b))):
            B = box[:i] + (sub,) + box[i + 1 :]
            states.append(
                walk(
                    child, B if side == "h" else hb, B if side == "d" else db, depth + 1
                )
            )
        return "SEPARATED" if all(x == "SEPARATED" for x in states) else "UNKNOWN"

    state = walk(r["tree"], root(t, h), () if d is None else root(t, d), 0)
    need(state == r["status"] and seen <= r["nodes"], "status mismatch")
    return state


def cut(t, r):
    x = r["tree"]
    e = error(t, r["profile"], Q(r["width"]), subset(t, "full"))
    h = response(t, -1, qv(x["ph"], 3))
    d = response(t, r["site"], qv(x["pd"], 4))
    zh = offset(e, x["zh"])
    zd = offset(e, x["zd"])
    differ = [
        i
        for i, (a, b, c, f, (_, _, lo, hi)) in enumerate(zip(h, d, zh, zd, e))
        if abs(a + c - b - f) > hi - lo
    ]
    need(not set(differ) & set(r["rows"]), "cut intersects collision")
    return sum(
        1 << k
        for k in {4 * elements(t)[4][i][0] + elements(t)[4][i][1] for i in differ}
    )


def verify_pairs(t, data):
    need(data["topology"] == t, "wrong topology")
    seen = set()
    counts = Counter()
    for r in data["records"]:
        j, p, w, idx = r["site"], r["profile"], Q(r["width"]), tuple(r["rows"])
        key = (j, p, w, idx)
        need(
            key not in seen
            and j in SITES[t]
            and p in PROFILES
            and w in (Q(1, 2), Q(1))
            and len(set(idx)) == len(idx)
            and all(type(i) is int and 0 <= i < len(elements(t)[4]) for i in idx),
            "invalid pair",
        )
        seen.add(key)
        e = error(t, p, w, idx)
        counts[verify(t, -1, j, idx, e, e, r)] += 1
    bseen = set()
    bc = Counter()
    for b in data["benchmark"]:
        p, w, j, name = b["profile"], Q(b["width"]), b["site"], b["design"]
        key = (p, w, j, name)
        need(key not in bseen, "duplicate benchmark")
        bseen.add(key)
        r = data["records"][b["receipt"]]
        need(
            (r["profile"], Q(r["width"]), r["site"], tuple(r["rows"]))
            == (p, w, j, subset(t, name)),
            "wrong reference",
        )
        bc[r["status"]] += 1
    need(
        bseen
        == set(
            product(
                PROFILES, (Q(1, 2), Q(1)), SITES[t], ("sparse", "distributed", "full")
            )
        ),
        "missing benchmark",
    )
    ds = set()
    cuts = 0
    for r in data["designs"]:
        p, obj = r["profile"], r["objective"]
        need(
            (p, obj) not in ds and p in PROFILES and obj in ("count", "workload"),
            "bad design",
        )
        ds.add((p, obj))
        cc = set()
        for item in r["cuts"]:
            rr = data["records"][item["receipt"]]
            c = item["mask"]
            need(
                rr["profile"] == p
                and rr["width"] == "1"
                and rr["status"] == "COLLISION"
                and cut(t, rr) == c,
                "invalid witness cut",
            )
            cc.add(c)
            cuts += 1
        possible = [m for m in range(256) if all(m & c for c in cc)]
        lo = min((cost(m, obj) for m in possible), default=None)
        need(lo == r["lower"], "wrong lower")
        u = r["upper_mask"]
        hi = None
        if u is not None:
            hi = cost(u, obj)
            need(u in possible and len(r["upper_receipts"]) == 3, "upper incomplete")
            sites = set()
            for i in r["upper_receipts"]:
                x = data["records"][i]
                need(
                    x["profile"] == p
                    and x["width"] == "1"
                    and x["status"] == "SEPARATED"
                    and tuple(x["rows"]) == maskrows(t, u),
                    "upper invalid",
                )
                sites.add(x["site"])
            need(sites == set(SITES[t]), "upper sites")
        else:
            need(not r["upper_receipts"], "false upper")
        need(
            hi == r["upper"]
            and len(r["attempted"]) <= 12
            and len(set(r["attempted"])) == len(r["attempted"]),
            "bounds/budget",
        )
        need(
            r["status"]
            == (
                "IMPOSSIBLE"
                if not possible
                else "OPTIMAL"
                if hi is not None and hi == lo
                else "BOUNDED"
                if hi is not None
                else "UNKNOWN"
            ),
            "bad status",
        )
    need(ds == set(product(PROFILES, ("count", "workload"))), "missing design")
    return dict(
        receipts=len(seen),
        statuses=dict(counts),
        benchmark=dict(bc),
        cuts=cuts,
        design_objectives=len(ds),
        enumerated_masks=256 * len(ds),
    )


def inside(e, r):
    # Independent latent interval intersection.
    k = len(e[0][1])
    lo = [Q(-1)] * k
    hi = [Q(1)] * k
    for x, (c, g, a, b) in zip(r, e):
        ids = [j for j, v in enumerate(g) if v]
        if not ids:
            if not a <= x - c <= b:
                return False
        else:
            j = ids[0]
            l, u = sorted(((x - c - b) / g[j], (x - c - a) / g[j]))
            lo[j] = max(lo[j], l)
            hi[j] = min(hi[j], u)
    return all(a <= b for a, b in zip(lo, hi))


def verify_episode(ep):
    t, p, f, j = ep["topology"], ep["profile"], ep["family"], ep["site"]
    par = qv(ep["params"], len(root(t, j)))
    truth = response(t, j, par)
    need(truth == qv(ep["truth"], len(truth)), "truth mismatch")
    y = qv(ep["observed"], len(truth))
    e = error(t, p, Q(1), subset(t, "full"))
    if f == "bounded":
        off = offset(e, ep["latent"])
        res = qv(ep["residual"], len(e))
        need(
            all(a <= r <= b for r, (_, _, a, b) in zip(res, e))
            and tuple(a + b + c for a, b, c in zip(truth, off, res)) == y,
            "bounded draw",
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
                "Gaussian rounding",
            )
    expected = {("sparse", "0"), ("full", "0")} | (
        {("full", "1/50")} if ep["episode"] < 2 else set()
    )
    need(
        {(o["design"], o["shift"]) for o in ep["outputs"]} == expected
        and len(ep["outputs"]) == len(expected),
        "missing acquisitions",
    )
    counts = Counter()
    validity = []
    for o in ep["outputs"]:
        idx = subset(t, o["design"])
        need(idx == tuple(o["rows"]), "wrong rows")
        obs = tuple(y[i] + Q(o["shift"]) for i in idx)
        E = error(t, p, Q(1), idx, f)
        point = ((Q(0), (), Q(0), Q(0)),) * len(idx)
        r = o["methods"]["CID"]
        poss = []
        compat = []
        need(
            [x["site"] for x in r["receipts"]] == list((-1,) + SITES[t]),
            "class references",
        )
        for x in r["receipts"]:
            status = verify(t, x["site"], None, idx, E, point, x, obs)
            counts[status] += 1
            if status != "SEPARATED":
                poss.append(x["site"])
            if status == "COLLISION":
                compat.append(x["site"])
        labels = {int(s >= 0) for s in poss}
        issue = next(iter(labels)) if compat and len(labels) == 1 else None
        need(
            r["site_support"] == poss
            and r["compatible"] == compat
            and r["issued"] == r["forced"] == issue
            and r["rejected"] == (not poss),
            "invalid CID decision",
        )
        valid = inside(E, tuple(a - truth[i] for a, i in zip(obs, idx)))
        if ep["stratum"] != "outside" and valid:
            need(
                j in poss and (issue is None or issue == int(j >= 0)),
                "conditional guarantee violated",
            )
        held = [i for i in range(len(truth)) if i not in idx]
        enc = [enclosure(t, s, root(t, s)) for s in poss]
        want = None
        if enc and all(x is not None for x in enc):
            want = [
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
        need(r["held_interval"] == want, "invalid heldout interval")
        for name, rr in o["methods"].items():
            need(
                rr["issued"] in (None, 0, 1) and rr["forced"] in (None, 0, 1),
                "invalid decision",
            )
            if name == "BMU":
                q = rr["p_damage"]
                if q is None:
                    need(rr["rejected"] and rr["issued"] is None, "zero evidence")
                else:
                    need(0 <= q <= 1, "invalid probability")
                    forced = None if abs(q - 0.5) <= 1e-12 else int(q > 0.5)
                    need(
                        rr["forced"] == forced
                        and rr["issued"]
                        == (forced if max(q, 1 - q) >= 0.95 - 1e-12 else None),
                        "posterior decision",
                    )
            if name.startswith("EDMF"):
                labs = {int(s >= 0) for s in rr["site_support"]}
                need(
                    rr["issued"] == (next(iter(labs)) if len(labs) == 1 else None),
                    "candidate decision",
                )
        need(
            o["methods"]["RM_continuous"]["objective"]
            <= o["methods"]["RM_grid"]["objective"] + 1e-8,
            "RM worse than grid",
        )
        validity.append(valid)
    return counts, validity


def main(t):
    el, H, V, F, _, _ = elements(t)
    ldl(add(*(mul(x, Q(72, 100)) for x in el), mul(H, Q(9, 10)), mul(V, Q(9, 10)), F))

    def read(name):
        with gzip.open(P / name, "rt") as f:
            return json.load(f)

    pair = verify_pairs(t, read(f"pairs_{t}.json.gz"))
    print("pair replay", t, pair, flush=True)
    count = Counter()
    eps = 0
    validity = 0
    for p, f in product(PROFILES, ("bounded", "gaussian")):
        data = read(f"episodes_{t}_{p}_{f}.json.gz")
        need(
            len(data) == 12 and [e["episode"] for e in data] == list(range(12)),
            "episode set",
        )
        for ep in data:
            need(
                (ep["topology"], ep["profile"], ep["family"]) == (t, p, f),
                "episode identity",
            )
            c, v = verify_episode(ep)
            count.update(c)
            validity += sum(v)
            eps += 1
        print("verified", t, p, f, flush=True)
    out = dict(
        topology=t,
        pair=pair,
        episodes=eps,
        observation_receipts=dict(count),
        inside_support_acquisitions=validity,
        fe_cache=response.cache_info()._asdict(),
    )
    (P / f"independent_{t}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1])
