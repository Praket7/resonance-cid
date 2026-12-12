"""Reconstruct bounds using the independent element assembly and exact solves."""

import gzip
import json
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path

from research.stage44b7 import independent as v

HERE = Path(__file__).resolve().parent
original_bounds = v.bounds


@lru_cache(maxsize=4096)
def linear(topology, site, box):
    c = tuple((a + b) / 2 for a, b in box)
    K = v.K(topology, site, c)
    R = v.v.inverse(K)
    B = []
    for i, (a, b) in enumerate(box):
        x, y = list(c), list(c)
        x[i], y[i] = a, b
        B.append(
            v.mm(
                R,
                v.mul(
                    v.add(
                        v.K(topology, site, tuple(y)),
                        v.mul(v.K(topology, site, tuple(x)), -1),
                    ),
                    Q(1, 2),
                ),
            )
        )
    U = v.add(*(tuple(tuple(abs(x) for x in row) for row in T) for T in B))
    q = max(map(sum, U))
    rho = v.relative(topology, site, box)
    assert 0 <= rho < 1
    factor = rho**2 / (1 - rho)
    loads = v.elements(topology)[5]
    u = tuple(v.v.solve(K, f) for f in loads)
    G = tuple(
        v.readings(topology, [tuple(-z for z in v.mv(T, x)) for x in u]) for T in B
    )
    energy = tuple(v.dot(f, x) for f, x in zip(loads, u))
    comp = []
    for x in u:
        rhs = v.mv(U, v.mv(U, tuple(map(abs, x))))
        b = None
        if q < 1:
            b = (max(rhs) / (1 - q),) * len(x)
            for _ in range(8):
                b = tuple(min(a, c) for a, c in zip(b, v.vsum(rhs, v.mv(U, b))))
            assert all(a >= c for a, c in zip(b, v.vsum(rhs, v.mv(U, b))))
        comp.append(b)
    r = []
    for l, n, k in v.elements(topology)[4]:
        i = v.dof(topology) * n + k
        tail = v.sqrtup(R[i][i] * energy[l]) * factor
        r.append(1000 * (min(tail, comp[l][i]) if comp[l] is not None else tail))
    return v.readings(topology, u), G, r, R, energy, factor, comp


def variant_bounds(mode):
    def bounds(t, j, box, idx, error, w):
        if mode == "quadratic_directional":
            return original_bounds(t, j, box, idx, error, w)
        c, G, r, R, energy, fac, comp = (
            linear(t, j, box) if mode == "linear" else v.enclosure(t, j, box)
        )
        mid = v.dot(tuple(c[i] for i in idx), w)
        radius = sum(abs(v.dot(tuple(g[i] for i in idx), w)) for g in G)
        tail = sum(abs(x) * r[i] for x, i in zip(w, idx))
        if mode == "linear":
            direct = []
            for l, eng in enumerate(energy):
                adj = [Q(0)] * len(R)
                for x, i in zip(w, idx):
                    ll, n, k = v.elements(t)[4][i]
                    if ll == l:
                        adj[v.dof(t) * n + k] += 1000 * x
                a = v.sqrtup(v.dot(adj, v.mv(R, adj)) * eng) * fac
                if comp[l] is not None:
                    a = min(a, v.dot(tuple(map(abs, adj)), comp[l]))
                direct.append(a)
            tail = min(tail, sum(direct))
        lo, hi = v.v.support(error, w)
        return mid - radius - tail + lo, mid + radius + tail + hi

    return bounds


def main():
    summary = {}
    for mode in ("linear", "quadratic_rows", "quadratic_directional"):
        v.bounds = variant_bounds(mode)
        counts = Counter()
        nodes = 0
        seconds = 0.0
        for topology in ("warren", "two_bay"):
            with gzip.open(HERE / f"{topology}_{mode}.json.gz", "rt") as f:
                rows = json.load(f)
            with gzip.open(
                HERE.parent / "stage44b7" / f"fresh_pairs_{topology}.json.gz", "rt"
            ) as f:
                source = json.load(f)
            assert len(rows) == len(source["benchmark"]) == 36
            for r, item in zip(rows, source["benchmark"], strict=True):
                assert all(r[k] == value for k, value in item.items())
                old = source["records"][item["receipt"]]
                idx = tuple(r["rows"])
                assert (
                    list(idx) == old["rows"]
                    and r["original_status"] == old["status"]
                    and r["original_nodes"] == old["nodes"]
                )
                assert 1 <= r["nodes"] <= 15
                error = v.error(topology, r["profile"], Q(r["width"]), idx)
                status = v.verify(topology, -1, r["site"], idx, error, error, r)
                assert status == "UNKNOWN" or status == old["status"]
                counts[status] += 1
                nodes += r["nodes"]
                seconds += r["seconds"]
        summary[mode] = dict(counts=counts, nodes=nodes, seconds=seconds, verified=72)
    v.bounds = original_bounds
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
