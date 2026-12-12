"""Exploratory B6-only direct determinant/Bernstein sign certificate.
Not part of frozen B7 qualification engine. No symbolic package required.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm, comb
from pathlib import Path
from collections import defaultdict
import gzip, json
from research.stage44b7 import legacy as m
from research.stage44b7 import independent as v

P = Path(__file__).resolve().parent
W = tuple(Q(x, 100000) for x in (-47828, -1086, 50000, -1086))
H = Q(-6275, 100000)
D = Q(-8300, 100000)


def matrix(j, independent=False):
    n = 3 if j == -1 else 4
    z = (Q(-1),) * n
    K = (v.K if independent else m.matrix)("truss", j, z)
    terms = []
    for i in range(n):
        x = list(z)
        x[i] = Q(1)
        A = (v.K if independent else m.matrix)("truss", j, tuple(x))
        terms.append(tuple(tuple(a - b for a, b in zip(r, s)) for r, s in zip(A, K)))
    f = v.elements("truss")[5][0] if independent else m.structure("truss")[4][0]
    # det [K f; -1000*w -threshold] = det(K)*(w^T u_mm-threshold).
    zero = (0,) * n
    unit = [tuple(int(i == k) for i in range(n)) for k in range(n)]
    A = []
    for i, row in enumerate(K):
        A.append(
            [
                {
                    k: x
                    for k, x in zip([zero] + unit, [a] + [T[i][j] for T in terms])
                    if x
                }
                for j, a in enumerate(row)
            ]
            + [{zero: f[i]} if f[i] else {}]
        )
    A.append(
        [{zero: -1000 * W[i]} if i < 4 and W[i] else {} for i in range(len(K))]
        + [{zero: -(H if j == -1 else D)}]
    )
    out = []
    for row in A:
        den = lcm(*(a.denominator for x in row for a in x.values()))
        out.append([{k: int(a * den) for k, a in x.items()} for x in row])
    return out, n


def pmul(a, b):
    out = defaultdict(int)
    for x, c in a.items():
        for y, d in b.items():
            out[tuple(i + j for i, j in zip(x, y))] += c * d
    return {k: v for k, v in out.items() if v}


def determinant(A, n, transpose=False):
    if transpose:
        A = [list(r) for r in zip(*A)]
    size = len(A)

    @lru_cache(None)
    def walk(mask):
        if not mask:
            return {(0,) * n: 1}
        row = size - mask.bit_count()
        out = defaultdict(int)
        for col in range(size):
            if not mask >> col & 1 or not A[row][col]:
                continue
            sign = -1 if (mask & ((1 << col) - 1)).bit_count() % 2 else 1
            for k, x in pmul(A[row][col], walk(mask ^ (1 << col))).items():
                out[k] += sign * x
        return {k: v for k, v in out.items() if v}

    return walk((1 << size) - 1)


def coefficients(poly):
    n = len(next(iter(poly)))
    degree = tuple(max(k[i] for k in poly) for i in range(n))
    # Tensor Bernstein coefficient on [0,1]^n: b_i=sum_{k<=i} a_k prod C(i,k)/C(deg,k).
    b = {}
    for i in product(*(range(d + 1) for d in degree)):
        s = Q(0)
        for k, a in poly.items():
            if all(x <= y for x, y in zip(k, i)):
                z = Q(a)
                for x, y, d in zip(k, i, degree):
                    z *= Q(comb(y, x), comb(d, x))
                s += z
        b[i] = s
    return degree, b


def split(b, degree, axis):
    left = {}
    right = {}
    n = degree[axis]
    other = [i for i in range(len(degree)) if i != axis]
    for c in product(*(range(degree[i] + 1) for i in other)):

        def key(j):
            a = list(c)
            a.insert(axis, j)
            return tuple(a)

        v = [b[key(j)] for j in range(n + 1)]
        l = [v[0]]
        r = [v[-1]]
        while len(v) > 1:
            v = [(a + b) / 2 for a, b in zip(v, v[1:])]
            l.append(v[0])
            r.append(v[-1])
        for j, x in enumerate(l):
            left[key(j)] = x
        for j, x in enumerate(reversed(r)):
            right[key(j)] = x
    return left, right


def certify(b, degree, maxnodes=4095):
    nodes = 0

    def walk(b, depth):
        nonlocal nodes
        nodes += 1
        if min(b.values()) > 0:
            return {"kind": "positive", "minimum": str(min(b.values()))}
        if nodes >= maxnodes or depth >= 24:
            return {"kind": "unknown"}
        # choose axis that improves the worst of the two child coefficient minima
        cand = []
        for i, d in enumerate(degree):
            if d:
                l, r = split(b, degree, i)
                cand.append((min(min(l.values()), min(r.values())), i, l, r))
        _, i, l, r = max(cand, key=lambda x: (x[0], x[1]))
        return dict(
            kind="split", axis=i, children=[walk(l, depth + 1), walk(r, depth + 1)]
        )

    tree = walk(b, 0)

    def ok(x):
        return (
            x["kind"] == "positive"
            or x["kind"] == "split"
            and all(ok(y) for y in x["children"])
        )

    return tree, nodes, ok(tree)


def main():
    cases = []
    for j in (-1, 3):
        A, n = matrix(j)
        p = determinant(A, n)
        p = {k: x * (1 if j == -1 else -1) for k, x in p.items()}
        deg, b = coefficients(p)
        tree, nodes, ok = certify(b, deg)
        cases.append(
            dict(
                site=j,
                degree=deg,
                polynomial=[[list(k), str(x)] for k, x in sorted(p.items())],
                tree=tree,
                nodes=nodes,
                positive=ok,
            )
        )
        print(
            j,
            "degree",
            deg,
            "terms",
            len(p),
            "nodes",
            nodes,
            "positive",
            ok,
            flush=True,
        )
    e = m.error("truss", "common").project((0, 1, 2, 3))
    lo, hi = e.bounds(W)
    gap = H - D + lo - hi
    out = dict(
        w=list(map(str, W)),
        healthy_lower=str(H),
        damage_upper=str(D),
        gap=str(gap),
        status="SEPARATED"
        if all(c["positive"] for c in cases) and gap > 0
        else "UNKNOWN",
        cases=cases,
    )
    with gzip.GzipFile(
        filename=str(P / "exploratory_polynomial.json.gz"), mode="wb", mtime=0
    ) as f:
        f.write(json.dumps(out, separators=(",", ":")).encode())
    print(out["status"], "gap", str(gap), flush=True)


if __name__ == "__main__":
    main()
