"""Exact virtual fixture response, not calibrated physical measurements."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

RADIUS = Q(1, 10)
DISP = Q(1, 5)
THRESHOLD = 2 * RADIUS


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def vec(p):
    return tuple(Q(v) for v in p)


def domain(site):
    return ((Q(-1), Q(1)),) * (3 if site < 0 else 4)


def midpoint(box):
    return tuple((a + b) / 2 for a, b in box)


def in_domain(p, site):
    return len(p) == len(domain(site)) and all(
        a <= v <= b for v, (a, b) in zip(p, domain(site))
    )


def check_box(box, site):
    need(
        len(box) == len(domain(site)) and all(-1 <= a <= b <= 1 for a, b in box),
        "invalid latent box",
    )


def constants(n):
    need(type(n) is int and n >= 3, "invalid port count")
    return (
        tuple(Q(100 + 10 * (i % 4)) for i in range(n)),
        tuple(Q(500 + 50 * (i % 3)) for i in range(n)),
        Q(80 + 10 * n),
    )


@lru_cache(maxsize=None)
def coordinates(n):
    return tuple((i, j) for i in range(n) for j in range(i, n))


@lru_cache(maxsize=None)
def catalog(n):
    lookup = {r: i for i, r in enumerate(coordinates(n))}
    groups = []
    for i in range(n):
        remote = tuple(tuple(sorted((i, (i + j) % n))) for j in (1, 2))
        for kind, rs, cost in (
            ("local", ((i, i),), 3),
            ("remote", remote, 4),
            ("bank", ((i, i),) + remote, 5),
        ):
            rows = sum(1 << lookup[tuple(r)] for r in set(rs))
            groups.append(
                dict(
                    name=f"{i + 1}:{kind}",
                    actuation=i,
                    rows=rows,
                    cost=cost,
                    read_channels=[i]
                    if kind == "local"
                    else (
                        [(i + 1) % n, (i + 2) % n]
                        if kind == "remote"
                        else [i, (i + 1) % n, (i + 2) % n]
                    ),
                )
            )
    return tuple(groups)


def bits(m):
    need(type(m) is int and m >= 0, "invalid bitmask")
    while m:
        b = m & -m
        yield b.bit_length() - 1
        m -= b


def rows_for(n, m):
    need(0 <= m < 1 << (3 * n), "group mask outside catalog")
    result = 0
    for i in bits(m):
        result |= catalog(n)[i]["rows"]
    return result


def group_cut(n, rowmask):
    return sum(1 << i for i, g in enumerate(catalog(n)) if rowmask & g["rows"])


def cost(n, m, objective):
    need(objective in ("count", "workload"), "unknown objective")
    return sum(1 if objective == "count" else catalog(n)[i]["cost"] for i in bits(m))


def rates(n, site, p):
    need(site == -1 or 0 <= site < n, "invalid damage site")
    p = vec(p)
    need(in_domain(p, site), "invalid latent point")
    k, f, g = constants(n)
    t, u, v = p[:3]
    k = [x * (1 + Q(3, 100) * t) for x in k]
    if site >= 0:
        k[site] *= Q(31, 40) - p[3] / 40  # 1-loss, from .8 to .75
    f = tuple(x * (1 + u / 10) for x in f)
    return tuple(k), f, g * (1 + v / 20)


def effective(k, f):
    need(k > 0 and f > 0, "nonpositive stiffness")
    return k * f / (k + f)


def force_from_rates(k, f, g):
    a = tuple(effective(x, y) for x, y in zip(k, f, strict=True))
    den = g + sum(a)
    return tuple(
        DISP * ((a[i] if i == j else 0) - a[i] * a[j] / den)
        for i, j in coordinates(len(a))
    )


@lru_cache(maxsize=32768)
def force(n, site, p):
    return force_from_rates(*rates(n, site, p))


@lru_cache(maxsize=65536)
def rate_bounds(n, site, box):
    check_box(box, site)
    # Damage coordinate reverses the branch-rate monotonicity.
    p0 = tuple(a for a, b in box)
    p1 = tuple(b for a, b in box)
    if site >= 0:
        p0 = p0[:3] + (box[3][1],)
        p1 = p1[:3] + (box[3][0],)
    k0, f0, g0 = rates(n, site, p0)
    k1, f1, g1 = rates(n, site, p1)
    return k0, k1, f0, f1, g0, g1


@lru_cache(maxsize=65536)
def intervals(n, site, box, method):
    k0, k1, f0, f1, g0, g1 = rate_bounds(n, site, box)
    lo = tuple(effective(x, y) for x, y in zip(k0, f0))
    hi = tuple(effective(x, y) for x, y in zip(k1, f1))
    d0 = g0 + sum(lo)
    d1 = g1 + sum(hi)
    out = []
    for i, j in coordinates(n):
        if method == "generic":
            # Standard dependency-blind interval evaluation.
            lower = -hi[i] * hi[j] / d0
            upper = -lo[i] * lo[j] / d1
            if i == j:
                lower += lo[i]
                upper += hi[i]
        elif method == "monotone":
            if i == j:
                b0 = d0 - lo[i]
                b1 = d1 - hi[i]
                lower = lo[i] * b0 / (lo[i] + b0)
                upper = hi[i] * b1 / (hi[i] + b1)
            else:
                b0 = d0 - lo[i] - lo[j]
                b1 = d1 - hi[i] - hi[j]
                lower = -hi[i] * hi[j] / (hi[i] + hi[j] + b0)
                upper = -lo[i] * lo[j] / (lo[i] + lo[j] + b1)
        else:
            raise ValueError("unknown enclosure")
        out.append((DISP * lower, DISP * upper))
    return tuple(out)


def differing(h, d):
    return sum(
        1 << i
        for i, (x, y) in enumerate(zip(h, d, strict=True))
        if abs(x - y) > THRESHOLD
    )


def collision(n, site, h, d, mask):
    a, b = force(n, -1, tuple(h)), force(n, site, tuple(d))
    return not differing(a, b) & mask


def witness(n, site, h, d):
    a, b = force(n, -1, tuple(h)), force(n, site, tuple(d))
    rm = differing(a, b)
    return dict(
        site=site,
        h=[str(x) for x in h],
        d=[str(x) for x in d],
        row_cut=rm,
        cut=group_cut(n, rm),
    )


def sample_points(site):
    return tuple(product((Q(-1), Q(0), Q(1)), repeat=len(domain(site))))


def split(box, i):
    a, b = box[i]
    m = (a + b) / 2
    need(a < b, "degenerate split")
    return box[:i] + ((a, m),) + box[i + 1 :], box[:i] + ((m, b),) + box[i + 1 :]


def pack_point(p):
    return [str(x) for x in p]


def gap(a, b):
    return max(b[0] - a[1], a[0] - b[1]) - THRESHOLD


def oracle(
    n, site, mask, method="monotone", budget=2047, maxdepth=20, seed_witness=None
):
    need(0 <= mask < 1 << len(coordinates(n)), "row mask outside catalog")
    need(
        type(budget) is int and budget >= 0 and type(maxdepth) is int and maxdepth >= 0,
        "invalid budget",
    )
    if budget == 0:
        return dict(status="UNKNOWN", nodes=0, tree=["U"])
    if seed_witness is not None:
        h, d = vec(seed_witness["h"]), vec(seed_witness["d"])
        need(collision(n, site, h, d, mask), "invalid seed collision")
        return dict(
            status="COLLISION", nodes=0, h=pack_point(h), d=pack_point(d), source="grid"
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
        H = intervals(n, -1, hbox, method)
        D = intervals(n, site, dbox, method)
        best = None
        for i in bits(mask):
            g = gap(H[i], D[i])
            if g > 0 and (best is None or g > best[0]):
                best = (g, i)
        if best is not None:
            return ["S", best[1], str(best[0])]
        h, d = midpoint(hbox), midpoint(dbox)
        if collision(n, site, h, d, mask):
            raise Found(h, d)
        if depth >= maxdepth:
            return ["U"]
        candidates = [
            (b - a, -side, -i, side, i)
            for side, box in enumerate((hbox, dbox))
            for i, (a, b) in enumerate(box)
        ]
        width, _, _, side, i = max(candidates)
        if not width:
            return ["U"]
        left, right = split((hbox, dbox)[side], i)
        children = (
            [visit(left, dbox, depth + 1), visit(right, dbox, depth + 1)]
            if side == 0
            else [visit(hbox, left, depth + 1), visit(hbox, right, depth + 1)]
        )
        return ["B", side, i, *children]

    try:
        tree = visit(domain(-1), domain(site), 0)
    except Found as e:
        return dict(
            status="COLLISION",
            nodes=count,
            h=pack_point(e.h),
            d=pack_point(e.d),
            source="subbox_midpoint",
        )

    def complete(t):
        return t[0] == "S" or t[0] == "B" and complete(t[3]) and complete(t[4])

    return dict(
        status="SEPARATED" if complete(tree) else "UNKNOWN", nodes=count, tree=tree
    )


def ambiguity(n):
    # Separate admitted alternative, not an element of the core target domain.
    # Original 100 N/mm branch and 300 N/mm fixture give 75 N/mm.
    # Damaged 80 N/mm branch and 1200 N/mm fixture also give 75 N/mm.
    k, f, g = constants(n)
    kh = list(k)
    fh = list(f)
    kd = list(k)
    fd = list(f)
    fh[0] = Q(300)
    kd[0] = Q(80)
    fd[0] = Q(1200)
    h = force_from_rates(kh, fh, g)
    d = force_from_rates(kd, fd, g)
    need(h == d, "compensation failed")
    return dict(
        kh=pack_point(kh),
        fh=pack_point(fh),
        kd=pack_point(kd),
        fd=pack_point(fd),
        g=str(g),
        forces=pack_point(h),
        status="COLLISION",
    )
