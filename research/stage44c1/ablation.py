"""Compare enclosure variants without changing the original search."""

import gzip
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

from research.stage44b7 import engine as e, new_model as model

HERE = Path(__file__).resolve().parent
MODES = ("linear", "quadratic_rows", "quadratic_directional")


class Variant(e.Engine):
    def __init__(self, mode):
        super().__init__(model, {"nodes": 15, "depth": 4, "order": 2})
        self.mode = mode

    def enclosure(self, topology, site, box):
        if self.mode != "linear":
            return super().enclosure(topology, site, box)
        key = topology, site, box
        if key in self.cache:
            return self.cache[key]
        center = e.mid(box)
        R = model.inverse(model.matrix(topology, site, center))
        terms = model.family(topology, site)[1]
        B = tuple(e.mul(e.mm(R, T), r) for T, r in zip(terms, e.rad(box)))
        U = e.add(*(e.ab(T) for T in B))
        q = max(map(sum, U))
        rho = model.relative_bound(topology, site, box)
        assert 0 <= rho < 1
        factor = rho**2 / (1 - rho)
        loads = model.structure(topology)[4]
        u = tuple(e.mv(R, f) for f in loads)
        energy = tuple(e.dot(f, x) for f, x in zip(loads, u))
        G = tuple(
            model.readrows(topology, [tuple(-z for z in e.mv(T, x)) for x in u])
            for T in B
        )
        comp = []
        for x in u:
            rhs = e.mv(U, e.mv(U, tuple(map(abs, x))))
            b = None
            if q < 1:
                b = (max(rhs) / (1 - q),) * len(x)
                for _ in range(8):
                    b = tuple(min(a, c) for a, c in zip(b, e.vadd(rhs, e.mv(U, b))))
                assert all(a >= c for a, c in zip(b, e.vadd(rhs, e.mv(U, b))))
            comp.append(b)
        remainder = []
        for load, node, component in model.structure(topology)[5]:
            i = model.dof(topology) * node + component
            tail = e.sqrtup(R[i][i] * energy[load]) * factor
            if comp[load] is not None:
                tail = min(tail, comp[load][i])
            remainder.append(1000 * tail)
        result = (
            model.readrows(topology, u),
            G,
            tuple(remainder),
            R,
            energy,
            factor,
            tuple(comp),
            G,
        )
        self.cache[key] = result
        return result

    def bounds(self, topology, site, box, rows, error, w):
        if self.mode != "quadratic_rows":
            return super().bounds(topology, site, box, rows, error, w)
        c, G, r, *_ = self.enclosure(topology, site, box)
        mid = e.dot(w, tuple(c[i] for i in rows))
        radius = sum(abs(e.dot(w, tuple(g[i] for i in rows))) for g in G)
        radius += sum(abs(a) * r[i] for a, i in zip(w, rows))
        lo, hi = error.bounds(w)
        return mid - radius + lo, mid + radius + hi


def main(topology, mode):
    with gzip.open(
        HERE.parent / "stage44b7" / f"fresh_pairs_{topology}.json.gz", "rt"
    ) as f:
        source = json.load(f)
    solver = Variant(mode)
    results = []
    for item in source["benchmark"]:
        original = source["records"][item["receipt"]]
        rows = tuple(original["rows"])
        error = model.error(topology, item["profile"], Q(item["width"])).project(rows)
        start = perf_counter()
        result = solver.decide(topology, -1, item["site"], rows, error, error)
        results.append(
            {
                **item,
                "rows": rows,
                "original_status": original["status"],
                "original_nodes": original["nodes"],
                "seconds": perf_counter() - start,
                **result,
            }
        )
    path = HERE / f"{topology}_{mode}.json.gz"
    with gzip.GzipFile(filename=str(path), mode="wb", mtime=0) as f:
        f.write(json.dumps(results, separators=(",", ":")).encode())
    print(topology, mode, len(results), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
