"""Independent exact-rational verifier. No imports of the production oracle,
model, optimizer or numerical proposal code. Force points solved from equilibrium.
"""

from fractions import Fraction as F
from itertools import combinations, product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import argparse, copy, gzip, hashlib, json, math, time

P = Path(__file__).resolve().parent
E = F(1, 10)
Q = F(1, 5)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def bits(x):
    check(type(x) is int and x >= 0, "invalid mask")
    return [j for j in range(x.bit_length()) if x >> j & 1]


def vec(x):
    return tuple(F(v) for v in x)


def coords(n):
    return tuple(combinations(range(n), 2))  # use upper triangular with diagonal below


@lru_cache(None)
def rows(n):
    return tuple((i, j) for i in range(n) for j in range(i, n))


def domain(s):
    return tuple((F(-1), F(1)) for _ in range(3 + (s >= 0)))


def assert_point(n, s, p):
    check(
        -1 <= s < n and len(p) == 3 + (s >= 0) and all(-1 <= x <= 1 for x in p),
        "inadmissible point",
    )


def physical_rates(n, s, p):
    assert_point(n, s, p)
    t, u, v = p[:3]
    structural = [F(100 + 10 * (i % 4)) * (100 + 3 * t) / 100 for i in range(n)]
    fixture = [F(500 + 50 * (i % 3)) * (10 + u) / 10 for i in range(n)]
    if s >= 0:
        structural[s] *= (31 - p[3]) / 40
    ground = F(80 + 10 * n) * (20 + v) / 20
    return structural, fixture, ground


def gaussian(A, b):
    # Full original hidden equilibrium matrix, not condensed rate formula.
    a = [list(row) + [v] for row, v in zip(A, b)]
    n = len(a)
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        check(pivot is not None, "singular equilibrium")
        a[j], a[pivot] = a[pivot], a[j]
        z = a[j][j]
        a[j] = [x / z for x in a[j]]
        for i in range(n):
            if i != j:
                z = a[i][j]
                a[i] = [u - z * v for u, v in zip(a[i], a[j])]
    x = [r[-1] for r in a]
    check(
        all(sum(r * v for r, v in zip(row, x)) == rhs for row, rhs in zip(A, b)),
        "equilibrium residual",
    )
    return x


def full_force(k, f, g):
    n = len(k)
    A = [[F(0)] * (n + 1) for _ in range(n + 1)]
    for i in range(n):
        A[i][i] = k[i] + f[i]
        A[i][n] = A[n][i] = -k[i]
    A[n][n] = g + sum(k)
    columns = []
    for j in range(n):
        b = [F(0)] * (n + 1)
        b[j] = f[j] * Q
        z = gaussian(A, b)
        columns.append([f[i] * ((Q if i == j else 0) - z[i]) for i in range(n)])
    check(
        all(columns[i][j] == columns[j][i] for i in range(n) for j in range(n)),
        "reciprocity",
    )
    return tuple(columns[j][i] for i, j in rows(n))


@lru_cache(maxsize=16384)
def point(n, s, p):
    return full_force(*physical_rates(n, s, p))


@lru_cache(maxsize=65536)
def ratebox(n, s, box):
    check(
        len(box) == len(domain(s)) and all(-1 <= a <= b <= 1 for a, b in box), "bad box"
    )
    # Evaluate independent physical rates at the relevant extreme corners.
    L = tuple(x[0] for x in box)
    U = tuple(x[1] for x in box)
    if s >= 0:
        L = L[:3] + (U[3],)
        U = U[:3] + (box[3][0],)
    k0, f0, g0 = physical_rates(n, s, L)
    k1, f1, g1 = physical_rates(n, s, U)
    # reciprocal compliance formulation, independently derived.
    a = tuple(1 / (1 / k + 1 / f) for k, f in zip(k0, f0))
    b = tuple(1 / (1 / k + 1 / f) for k, f in zip(k1, f1))
    return a, b, g0, g1


def elastic(a, g, i, j):
    return Q * ((a[i] if i == j else 0) - a[i] * a[j] / (g + sum(a)))


@lru_cache(maxsize=65536)
def interval(n, s, box, method):
    a, b, g0, g1 = ratebox(n, s, box)
    out = []
    for i, j in rows(n):
        if method == "monotone":
            if i == j:
                lo, hi = elastic(a, g0, i, j), elastic(b, g1, i, j)
            else:
                x = list(a)
                y = list(b)
                x[i] = b[i]
                x[j] = b[j]
                y[i] = a[i]
                y[j] = a[j]
                lo, hi = elastic(x, g0, i, j), elastic(y, g1, i, j)
        elif method == "generic":
            # positive-product and reciprocal interval bounds.
            lo = -Q * b[i] * b[j] / (g0 + sum(a))
            hi = -Q * a[i] * a[j] / (g1 + sum(b))
            if i == j:
                lo += Q * a[i]
                hi += Q * b[i]
        else:
            raise ValueError("invalid method")
        check(lo <= hi, "invalid interval")
        out.append((lo, hi))
    return tuple(out)


@lru_cache(maxsize=16384)
def aratio(n, s, box):
    # Positive fractional linear ratios achieve extrema on corners;
    # only one branch depends on the loss parameter, monotonically.
    corners = []
    for p in product(*(tuple(dict.fromkeys(ab)) for ab in box)):
        k, f, g = physical_rates(n, s, p)
        corners.append(tuple(1 / (1 / x + 1 / y) for x, y in zip(k, f)))
    return {
        (i, j): (min(a[i] / a[j] for a in corners), max(a[i] / a[j] for a in corners))
        for i in range(n)
        for j in range(n)
    }


def multiply(a, b):
    return a[0] * b[0], a[1] * b[1]


def reciprocal(a):
    return 1 / a[1], 1 / a[0]


def intersection(a, b):
    c = max(a[0], b[0]), min(a[1], b[1])
    check(c[0] <= c[1], "empty analytic ratio enclosure")
    return c


@lru_cache(maxsize=65536)
def ratio(n, s, box, r, t):
    i, j = rows(n)[r]
    k, l = rows(n)[t]
    ar = aratio(n, s, box)
    lo, hi, g0, g1 = ratebox(n, s, box)

    def B(i, j):
        terms = [ar[h, j] for h in range(n) if h != i]
        return (
            g0 / hi[j] + sum(z[0] for z in terms),
            g1 / lo[j] + sum(z[1] for z in terms),
        )

    def diag_off(i, k, l):
        return intersection(multiply(ar[i, k], B(i, l)), multiply(ar[i, l], B(i, k)))

    if i != j and k != l:
        raw = intersection(multiply(ar[i, k], ar[j, l]), multiply(ar[i, l], ar[j, k]))
    elif i == j and k != l:
        raw = diag_off(i, k, l)
    elif i != j and k == l:
        raw = reciprocal(diag_off(k, i, j))
    else:
        b1 = (
            g0 + sum(lo[h] for h in range(n) if h != i),
            g1 + sum(hi[h] for h in range(n) if h != i),
        )
        b2 = (
            g0 + sum(lo[h] for h in range(n) if h != k),
            g1 + sum(hi[h] for h in range(n) if h != k),
        )
        raw = multiply(ar[i, k], multiply(b1, reciprocal(b2)))
    I = interval(n, s, box, "monotone")
    mag = lambda a: min(abs(a[0]), abs(a[1])) if a[0] * a[1] > 0 else F(0)
    ly = mag(I[t])
    lx = mag(I[r])
    if lx <= E or ly <= E or raw[0] * ly <= E:
        return None
    return (raw[0] * ly - E) / (ly + E), (raw[1] * ly + E) / (ly - E)


@lru_cache(None)
def catalog(n):
    out = []
    for i in range(n):
        targets = [(i + 1) % n, (i + 2) % n]
        for kind, ch, cost in (
            ("local", [i], 3),
            ("remote", targets, 4),
            ("bank", [i] + targets, 5),
        ):
            rs = sum(1 << rows(n).index(tuple(sorted((i, j)))) for j in ch)
            out.append(
                dict(
                    name=f"{i + 1}:{kind}",
                    actuation=i,
                    rows=rs,
                    cost=cost,
                    read_channels=ch,
                )
            )
    return tuple(out)


def union(n, mask):
    check(0 <= mask < 1 << (3 * n), "bad design mask")
    r = 0
    for j in bits(mask):
        r |= catalog(n)[j]["rows"]
    return r


def cost(n, mask, obj):
    return sum(1 if obj == "count" else catalog(n)[j]["cost"] for j in bits(mask))


def cut_of(n, h, d):
    rm = sum(1 << i for i, (x, y) in enumerate(zip(h, d)) if abs(x - y) > 2 * E)
    return rm, sum(1 << i for i, g in enumerate(catalog(n)) if g["rows"] & rm)


def check_cut(n, w):
    h = point(n, -1, vec(w["h"]))
    d = point(n, w["site"], vec(w["d"]))
    r, c = cut_of(n, h, d)
    check((r, c) == (w["row_cut"], w["cut"]), "incorrect cut")
    return c


def check_collision(n, r):
    h = point(n, -1, vec(r["h"]))
    d = point(n, r["site"], vec(r["d"]))
    # construct actual common observation midpoint; independently check both errors
    for i in bits(r["rows"]):
        y = (h[i] + d[i]) / 2
        check(abs(y - h[i]) <= E and abs(y - d[i]) <= E, "false collision")


def sep(a, b):
    return max(b[0] - a[1], a[0] - b[1])


def check_tree(n, r, counts, method):
    s = r["site"]
    selected = set(bits(r["rows"]))

    def visit(t, H, D, depth):
        tag = t[0]
        counts[tag] += 1
        if tag == "U":
            check(len(t) == 1, "bad unknown leaf")
            return False
        if tag == "S":
            check(len(t) == 3 and t[1] in selected, "bad separator coordinate")
            i = t[1]
            g = sep(interval(n, -1, H, method)[i], interval(n, s, D, method)[i]) - 2 * E
            check(g > 0 and g == F(t[2]), "false force separation")
            return True
        if tag == "R":
            check(
                len(t) == 4
                and method == "monotone"
                and t[1] in selected
                and t[2] in selected
                and t[1] != t[2],
                "invalid ratio leaf",
            )
            a = ratio(n, -1, H, t[1], t[2])
            b = ratio(n, s, D, t[1], t[2])
            check(a is not None and b is not None, "invalid noisy denominator")
            g = sep(a, b)
            check(g > 0 and g == F(t[3]), "false ratio separation")
            return True
        check(tag == "B" and len(t) == 5, "invalid tree")
        side, j = t[1:3]
        check(type(side) is int and side in (0, 1), "invalid split side")
        X = H if side == 0 else D
        check(type(j) is int and 0 <= j < len(X), "bad split axis")
        a, b = X[j]
        check(a < b, "degenerate split")
        mid = (a + b) / 2
        L = X[:j] + ((a, mid),) + X[j + 1 :]
        U = X[:j] + ((mid, b),) + X[j + 1 :]
        # always check both branches, even if one is unresolved.
        l = visit(t[3], L, D, depth + 1) if side == 0 else visit(t[3], H, L, depth + 1)
        u = visit(t[4], U, D, depth + 1) if side == 0 else visit(t[4], H, U, depth + 1)
        return l and u

    complete = visit(r["tree"], domain(-1), domain(s), 0)
    check(r["status"] == ("SEPARATED" if complete else "UNKNOWN"), "false cover status")


def check_receipt(n, r, c, base=None):
    check(r["status"] in ("SEPARATED", "COLLISION", "UNKNOWN"), "bad status")
    check(
        type(r["rows"]) is int
        and 0 <= r["rows"] < 1 << len(rows(n))
        and 0 <= r["site"] < n,
        "bad pair",
    )
    c["receipts"] += 1
    c[r["status"]] += 1
    if r["status"] == "COLLISION":
        check_collision(n, r)
    elif "base_receipt" in r:
        check(base is not None and r["base_receipt"] in base, "missing base receipt")
        b = base[r["base_receipt"]]
        check(
            (b["site"], b["rows"], b["status"]) == (r["site"], r["rows"], r["status"]),
            "wrong base link",
        )
    else:
        check_tree(n, r, c, r.get("method", "monotone"))


def check_design(n, d, receipts):
    rs = union(n, d["mask"])
    seen = []
    for ref in d["receipts"]:
        r = receipts[ref]
        check(r["rows"] == rs, "wrong design row mask")
        seen.append((r["site"], r["status"]))
    check([s for s, t in seen] == list(range(len(seen))), "wrong site sequence")
    sts = [t for s, t in seen]
    check(
        (
            d["status"] == "COLLISION"
            and sts[-1] == "COLLISION"
            and "COLLISION" not in sts[:-1]
        )
        or (
            len(sts) == n
            and "COLLISION" not in sts
            and d["status"] == ("UNKNOWN" if "UNKNOWN" in sts else "SEPARATED")
        ),
        "invalid design status",
    )


def independent_lower(n, cuts, obj, upper):
    # Exhaustively enumerate all subsets with cost below or equal to upper.
    # Positive minimum cost bounds subset cardinality. Independent of master recursion.
    lo = None
    best = None
    tested = 0
    hits = 0
    mincost = 1 if obj == "count" else min(g["cost"] for g in catalog(n))
    for k in range(min(3 * n, upper // mincost) + 1):
        for comb in combinations(range(3 * n), k):
            c = sum(1 if obj == "count" else catalog(n)[j]["cost"] for j in comb)
            if c > upper:
                continue
            tested += 1
            mask = sum(1 << j for j in comb)
            if all(mask & x for x in cuts):
                hits += 1
                if lo is None or (c, mask) < (lo, best):
                    lo, best = c, mask
    check(lo is not None, "upper bound not compatible with cuts")
    return dict(lower=lo, witness_mask=best, enumerated=tested, hitting_sets=hits)


def check_greedy(n, g, designs):
    mask = (1 << (3 * n)) - 1
    check(sorted(g["order"]) == list(range(3 * n)), "bad order")
    check(len(g["attempts"]) == 3 * n, "incomplete greedy")
    for j, (k, c, s) in zip(g["order"], g["attempts"]):
        check(
            j == k and c == mask & ~(1 << j) and designs[str(c)]["status"] == s,
            "bad greedy replay",
        )
        if s == "SEPARATED":
            mask = c
    check(
        mask == g["mask"]
        and g["count"] == cost(n, mask, "count")
        and g["workload"] == cost(n, mask, "workload"),
        "bad greedy cost",
    )


def load(name):
    f = P / name
    if f.exists():
        return json.loads(f.read_text())
    return json.loads(gzip.decompress(f.with_suffix(".json.gz").read_bytes()))


def verify(n, kind, b, r=None):
    start = time.perf_counter()
    d = b if r is None else r
    c = Counter()
    if r is None:
        check(tuple(b["catalog"]) == catalog(n), "catalog mismatch")
        check(tuple(map(tuple, b["coordinates"])) == rows(n), "coordinate mismatch")
    else:
        check(
            d["base_sha256"]
            == hashlib.sha256(json.dumps(b, sort_keys=True).encode()).hexdigest(),
            "base digest mismatch",
        )
    cuts = [check_cut(n, w) for w in d["cuts"]]
    c["cuts"] = len(cuts)
    for k, p in d["receipts"].items():
        check_receipt(n, p, c, b["receipts"] if r else None)
    for k, z in d["designs"].items():
        check(int(k) == z["mask"], "design index mismatch")
        check_design(n, z, d["receipts"])
        c["designs"] += 1
    opt = {}
    for obj, z in d["optima"].items():
        check(
            d["designs"][str(z["mask"])]["status"] == "SEPARATED",
            "invalid upper design",
        )
        check(cost(n, z["mask"], obj) == z["upper"], "incorrect upper cost")
        check(
            z["groups"] == [catalog(n)[j]["name"] for j in bits(z["mask"])],
            "group names",
        )
        v = independent_lower(n, cuts, obj, z["upper"])
        check(
            v["lower"] == z["lower"]
            and z["status"] == ("OPTIMAL" if z["lower"] == z["upper"] else "BOUNDED"),
            "incorrect certified bound",
        )
        opt[obj] = dict(**v, upper=z["upper"], status=z["status"])
    for g in d["greedy"]:
        check_greedy(n, g, d["designs"])
    check(len(d["greedy"]) == 8, "greedy count")
    if r is None:
        a = b["negative_controls"]["ambiguity"]
        h = full_force(vec(a["kh"]), vec(a["fh"]), F(a["g"]))
        z = full_force(vec(a["kd"]), vec(a["fd"]), F(a["g"]))
        check(
            h == z == vec(a["forces"]) and a["status"] == "COLLISION", "bad ambiguity"
        )
        check(
            b["negative_controls"]["zero_budget"]
            == dict(status="UNKNOWN", nodes=0, tree=["U"]),
            "zero budget",
        )
        for q in b["comparison"]:
            x = b["receipts"][q["receipt"]]
            check(
                x["rows"] == union(n, q["mask"])
                and (x["site"], x["method"], x["budget"], x["status"], x["nodes"])
                == (q["site"], q["method"], q["budget"], q["status"], q["nodes"]),
                "comparison mismatch",
            )
    exhaustive = None
    if n == 3:
        # Every finite mask: necessary-cut exclusion, verified upper-superset acceptance,
        # or unclassified. This is NOT explicit nonlinear evaluation of all 512.
        sep_masks = [
            x["mask"] for x in d["designs"].values() if x["status"] == "SEPARATED"
        ]
        ex = Counter()
        for mask in range(1 << (3 * n)):
            infeas = any(not mask & x for x in cuts)
            feas = any(mask & x == x for x in sep_masks)
            check(not (infeas and feas), "incompatible cut and certificate")
            ex[
                "cut_excluded"
                if infeas
                else "certified_superset"
                if feas
                else "unclassified"
            ] += 1
        exhaustive = dict(ex)
        check(sum(ex.values()) == 512, "not exhaustive")
    # Mutation tests on one actual witness and one verified leaf; reject false proof.
    bad = copy.deepcopy(d["cuts"][0])
    bad["cut"] ^= 1
    try:
        check_cut(n, bad)
    except ValueError:
        pass
    else:
        raise ValueError("cut mutation accepted")
    sep_r = next(
        (
            p
            for p in d["receipts"].values()
            if p["status"] == "SEPARATED" and "tree" in p
        ),
        None,
    )
    if sep_r:
        bad = copy.deepcopy(sep_r)

        def alter(t):
            if t[0] in ("S", "R"):
                t[-1] = str(F(t[-1]) + 1)
                return True
            if t[0] == "B":
                return alter(t[3]) or alter(t[4])
            return False

        check(alter(bad["tree"]), "no leaf")
        try:
            check_receipt(n, bad, Counter())
        except ValueError:
            pass
        else:
            raise ValueError("false leaf accepted")
    return dict(
        n=n,
        kind=kind,
        counts=dict(c),
        optima=opt,
        exhaustive=exhaustive,
        mutation_checks=1 + int(sep_r is not None),
        seconds=time.perf_counter() - start,
    )


def run(n):
    b = load(f"case_{n}.json")
    r = load(f"refined_{n}.json")
    result = [verify(n, "frozen", b), verify(n, "refined", b, r)]
    path = P / f"independent_{n}.json"
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--size", type=int, choices=(3, 5, 8), required=True)
    run(parser.parse_args().size)
