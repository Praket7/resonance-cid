"""Exact affine Schur outer cover with true-model collision witnesses.

An overlap of outer enclosures is never reported as actual nonidentifiability.
"""

from dataclasses import dataclass
from fractions import Fraction as Q

from identifiability import (
    BoxImage,
    Problem,
    digest,
    propose,
    rat,
    receipt,
    require,
    strings,
    verify,
)
from models import msum, scale, spd, spring_elements, symvec


def transpose(a):
    return [list(row) for row in zip(*a, strict=True)]


def product(a, b):
    require(len(a[0]) == len(b), "matrix product shape")
    return [
        [
            sum(x * y for x, y in zip(row, col, strict=True))
            for col in zip(*b, strict=True)
        ]
        for row in a
    ]


def absolute(a):
    return [[abs(v) for v in row] for row in a]


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def norm(a):
    return max(sum(abs(v) for v in r) for r in a)


def inverse(a):
    n = len(a)
    require(n and all(len(r) == n for r in a), "square inverse required")
    aug = [list(r) + e for r, e in zip(a, eye(n), strict=True)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if aug[i][j]), None)
        require(pivot is not None, "singular interior")
        aug[j], aug[pivot] = aug[pivot], aug[j]
        v = aug[j][j]
        aug[j] = [x / v for x in aug[j]]
        for i in range(n):
            if i != j and aug[i][j]:
                v = aug[i][j]
                aug[i] = [x - v * y for x, y in zip(aug[i], aug[j], strict=True)]
    out = [r[n:] for r in aug]
    require(product(a, out) == eye(n), "inverse check")
    return out


def slice2(a, i, j):
    return [list(r[j:]) for r in a[i:]]


def matrix_data(a):
    return [strings(r) for r in a]


@dataclass(frozen=True)
class AffineSchur:
    """Symmetric rational affine K, observed first p ports; true root parameters [-1,1]."""

    center: tuple
    terms: tuple
    ports: int

    def __post_init__(self):
        center = tuple(tuple(rat(v) for v in r) for r in self.center)
        terms = tuple(tuple(tuple(rat(v) for v in r) for r in a) for a in self.terms)
        n = len(center)
        require(type(self.ports) is int and 0 < self.ports <= n, "port dimension")
        symvec(center)
        for a in terms:
            require(len(a) == n, "term dimension")
            symvec(a)
        require(spd(center), "nominal matrix not SPD")
        object.__setattr__(self, "center", center)
        object.__setattr__(self, "terms", terms)

    def data(self):
        return {
            "center": matrix_data(self.center),
            "terms": [matrix_data(x) for x in self.terms],
            "ports": self.ports,
        }

    def root(self):
        return ((Q(-1), Q(1)),) * len(self.terms)

    def check_box(self, box):
        require(
            len(box) == len(self.terms)
            and all(Q(-1) <= a <= b <= Q(1) for a, b in box),
            "invalid parameter box",
        )

    def matrix(self, z):
        z = tuple(map(rat, z))
        require(
            len(z) == len(self.terms) and all(abs(v) <= 1 for v in z),
            "point outside root",
        )
        return msum(
            [self.center, *[scale(a, v) for a, v in zip(self.terms, z, strict=True)]]
        )

    def evaluate(self, z):
        k = self.matrix(z)
        p = self.ports
        a = [r[:p] for r in k[:p]]
        if len(k) == p:
            return symvec(a)
        b = [r[:p] for r in k[p:]]
        c = slice2(k, p, p)
        return symvec(
            msum([a, scale(product(transpose(b), product(inverse(c), b)), -1)])
        )

    def enclose(self, box):
        self.check_box(box)
        mid = tuple((a + b) / 2 for a, b in box)
        radii = tuple((b - a) / 2 for a, b in box)
        k = self.matrix(mid)
        terms = [scale(a, v) for a, v in zip(self.terms, radii, strict=True)]
        n = len(k)
        p = self.ports
        if p == n:
            return BoxImage(symvec(k), tuple(symvec(a) for a in terms)), Q(0), Q(0)
        c = slice2(k, p, p)
        b = [r[:p] for r in k[p:]]
        # Center inverse exact; no floating proposals needed for these small models.
        try:
            r = inverse(c)
        except ValueError:
            return None, None, None
        t = eye(p) + scale(product(r, b), -1)
        tt = transpose(t)
        u = msum(
            [
                [[Q(0)] * (n - p) for _ in range(n - p)],
                *[absolute(product(r, slice2(a, p, p))) for a in terms],
            ]
        )
        q = norm(u)
        if q >= 1:
            return None, q, None
        v = [product(a, t)[p:] for a in [k, *terms]]
        require(all(x == 0 for row in v[0] for x in row), "nonzero center residual")
        j = msum([absolute(a) for a in v])
        w = msum([absolute(product(r, a)) for a in v])
        cols = [max(row[i] for row in w) / (1 - q) for i in range(p)]
        z = [cols[:] for _ in range(n - p)]
        for _ in range(6):
            update = msum([w, product(u, z)])
            z = [
                [min(a, b) for a, b in zip(x, y, strict=True)]
                for x, y in zip(z, update, strict=True)
            ]
        update = msum([w, product(u, z)])
        require(
            all(
                a >= b
                for x, y in zip(z, update, strict=True)
                for a, b in zip(x, y, strict=True)
            ),
            "supersolution failed",
        )
        rem = product(transpose(j), z)
        # S symmetric, so choose min of the two proven directed entry bounds.
        rb = [min(rem[i][j], rem[j][i]) for i in range(p) for j in range(i, p)]
        # The Schur correction is negative semidefinite if interior is SPD
        # throughout box (center SPD, continuous nonsingular C by contraction).
        # Use one-sided diagonal remainder, symmetric off-diagonal remainder.
        c0 = list(symvec(product(tt, product(k, t))))
        gens = [symvec(product(tt, product(a, t))) for a in terms]
        coords = [(i, j) for i in range(p) for j in range(i, p)]
        for h, (i, j) in enumerate(coords):
            width = rb[h]
            if i == j and spd(c):
                c0[h] -= width / 2
                width /= 2
            if width:
                gens.append(
                    tuple(width if x == h else Q(0) for x in range(len(coords)))
                )
        return BoxImage(tuple(c0), tuple(gens)), q, max(rb)


def spring_box(n, ports, edges, bounds):
    """Positive affine spring coefficients, exact whole-domain SPD by grounding."""
    require(len(edges) == len(bounds), "spring range shape")
    bounds = tuple((rat(a), rat(b)) for a, b in bounds)
    require(all(0 < a <= b for a, b in bounds), "nonpositive spring range")
    el = spring_elements(n, edges)
    # Strictly positive lower stiffness and exact SPD proves every parameter state SPD.
    require(
        spd(msum(scale(a, lo) for a, (lo, hi) in zip(el, bounds, strict=True))),
        "mechanism",
    )
    center = msum(
        scale(a, (lo + hi) / 2) for a, (lo, hi) in zip(el, bounds, strict=True)
    )
    terms = tuple(
        scale(a, (hi - lo) / 2)
        for a, (lo, hi) in zip(el, bounds, strict=True)
        if lo != hi
    )
    return AffineSchur(center, terms, ports)


def local_to_global(box, z):
    require(
        len(z) == len(box) and all(abs(v) <= 1 for v in z),
        "local parameters outside box",
    )
    return tuple(
        (a + b) / 2 + (b - a) * v / 2 for (a, b), v in zip(box, z, strict=True)
    )


def projected_problem(h, d, rows, eh, ed, scales):
    return Problem(h.project(rows), d.project(rows), eh, ed, scales)


def point_problem(h, d, zh, zd, rows, eh, ed, scales):
    return projected_problem(
        BoxImage(h.evaluate(zh)), BoxImage(d.evaluate(zd)), rows, eh, ed, scales
    )


def split_box(box, i):
    a, b = box[i]
    require(a < b, "cannot split degenerate parameter")
    mid = (a + b) / 2
    return box[:i] + ((a, mid),) + box[i + 1 :], box[:i] + ((mid, b),) + box[i + 1 :]


def cover_data(h, d, rows, eh, ed, scales):
    return {
        "healthy": h.data(),
        "modified": d.data(),
        "map": [strings(r) for r in rows],
        "healthy_error": strings(eh),
        "modified_error": strings(ed),
        "scale": strings(scales),
    }


def solve_cover(h, d, rows, eh, ed, scales, max_depth=18, max_nodes=2047):
    """Finite binary covering tree or an exact true-point collision witness."""
    require(
        type(max_depth) is int
        and max_depth >= 0
        and type(max_nodes) is int
        and max_nodes >= 1,
        "invalid cover limits",
    )
    seen = 0

    def walk(hbox, dbox, depth):
        nonlocal seen
        if seen >= max_nodes:
            return {"kind": "unresolved"}
        seen += 1
        hi, _, _ = h.enclose(hbox)
        di, _, _ = d.enclose(dbox)
        if hi is not None and di is not None:
            p = projected_problem(hi, di, rows, eh, ed, scales)
            r = propose(p)
            if r["status"] == "SEPARATED":
                return {"kind": "separated", "receipt": r}
            z = tuple(Q(x) for x in r["primal"])
            zh = local_to_global(hbox, z[: len(hbox)])
            start = len(hi.generators)
            zd = local_to_global(dbox, z[start : start + len(dbox)])
            try:
                actual = point_problem(h, d, zh, zd, rows, eh, ed, scales)
                true = receipt(actual, (), (Q(0),) * len(rows))
            except ValueError:
                true = None
            if true is not None and true["status"] == "COLLISION":
                return {
                    "kind": "collision",
                    "healthy_parameters": strings(zh),
                    "modified_parameters": strings(zd),
                    "receipt": true,
                }
        if depth >= max_depth or seen >= max_nodes:
            return {"kind": "unresolved"}
        choices = [
            ((b - a) * norm(term), side, i)
            for side, family, box in (("h", h, hbox), ("d", d, dbox))
            for i, ((a, b), term) in enumerate(zip(box, family.terms, strict=True))
            if a < b and norm(term) > 0
        ]
        if not choices:
            return {"kind": "unresolved"}
        _, side, i = max(choices)
        lo, hi = split_box(hbox if side == "h" else dbox, i)
        children = []
        for box in (lo, hi):
            child = walk(
                box if side == "h" else hbox, box if side == "d" else dbox, depth + 1
            )
            if child["kind"] == "collision":
                return child  # existential global witness; no need to cover siblings
            children.append(child)
        return {"kind": "split", "side": side, "parameter": i, "children": children}

    tree = walk(h.root(), d.root(), 0)
    status, stats = check_tree(h, d, rows, eh, ed, scales, tree)
    return {
        "problem_sha256": digest(cover_data(h, d, rows, eh, ed, scales)),
        "status": status,
        "tree": tree,
        "stats": stats,
    }


def check_tree(h, d, rows, eh, ed, scales, tree):
    """Rebuild every leaf enclosure, split both halves exactly, verify true collisions."""
    stats = {
        "nodes": 0,
        "separated_leaves": 0,
        "unresolved_leaves": 0,
        "collision_leaves": 0,
        "max_depth": 0,
    }
    gaps = []

    def walk(node, hbox, dbox, depth):
        stats["nodes"] += 1
        stats["max_depth"] = max(stats["max_depth"], depth)
        kind = node["kind"]
        if kind == "collision":
            require(
                set(node)
                == {"kind", "healthy_parameters", "modified_parameters", "receipt"},
                "collision schema",
            )
            zh, zd = (
                tuple(map(rat, node["healthy_parameters"])),
                tuple(map(rat, node["modified_parameters"])),
            )
            require(len(zh) == len(hbox) and len(zd) == len(dbox), "true witness shape")
            require(
                all(
                    a <= v <= b
                    for box, z in ((hbox, zh), (dbox, zd))
                    for (a, b), v in zip(box, z, strict=True)
                ),
                "witness outside box",
            )
            p = point_problem(h, d, zh, zd, rows, eh, ed, scales)
            require(
                verify(p, node["receipt"]) and node["receipt"]["status"] == "COLLISION",
                "invalid true witness",
            )
            stats["collision_leaves"] += 1
            return "COLLISION"
        if kind == "separated":
            require(set(node) == {"kind", "receipt"}, "separation schema")
            hi, _, _ = h.enclose(hbox)
            di, _, _ = d.enclose(dbox)
            require(
                hi is not None and di is not None, "missing verified outer enclosure"
            )
            p = projected_problem(hi, di, rows, eh, ed, scales)
            require(
                verify(p, node["receipt"]) and node["receipt"]["status"] == "SEPARATED",
                "invalid outer separation",
            )
            gaps.append(Q(node["receipt"]["lower"]))
            stats["separated_leaves"] += 1
            return "SEPARATED"
        if kind == "unresolved":
            require(set(node) == {"kind"}, "unresolved schema")
            stats["unresolved_leaves"] += 1
            return "UNRESOLVED"
        require(
            kind == "split" and set(node) == {"kind", "side", "parameter", "children"},
            "split schema",
        )
        side, i = node["side"], node["parameter"]
        require(
            side in ("h", "d")
            and type(i) is int
            and 0 <= i < len(hbox if side == "h" else dbox),
            "bad split",
        )
        require(
            type(node["children"]) is list and len(node["children"]) == 2,
            "both children required",
        )
        boxes = split_box(hbox if side == "h" else dbox, i)
        states = [
            walk(
                child,
                box if side == "h" else hbox,
                box if side == "d" else dbox,
                depth + 1,
            )
            for child, box in zip(node["children"], boxes, strict=True)
        ]
        return (
            "COLLISION"
            if "COLLISION" in states
            else "SEPARATED"
            if all(x == "SEPARATED" for x in states)
            else "UNRESOLVED"
        )

    state = walk(tree, h.root(), d.root(), 0)
    stats["minimum_leaf_lower"] = str(min(gaps)) if gaps else None
    return state, stats


def verify_cover(h, d, rows, eh, ed, scales, result):
    try:
        require(
            set(result) == {"problem_sha256", "status", "tree", "stats"}, "cover schema"
        )
        require(
            result["problem_sha256"] == digest(cover_data(h, d, rows, eh, ed, scales)),
            "cover hash mismatch",
        )
        state, stats = check_tree(h, d, rows, eh, ed, scales, result["tree"])
        return result["status"] == state and result["stats"] == stats
    except (
        ValueError,
        TypeError,
        KeyError,
        IndexError,
        ZeroDivisionError,
        RecursionError,
    ):
        return False
