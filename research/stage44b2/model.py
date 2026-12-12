"""Rational piecewise Euler-Bernoulli cantilever response. No field calibration."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

H = 400
LOADS = ((100, 0), (0, 40000))
REGIMES = ("fixed", "narrow", "broad", "broad_noisy")
DESIGNS = ("empty", "tip_F_w", "tip_FM_w", "force_all_w", "force_all", "full")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def rat(x):
    need(type(x) in (int, str, Q), "exact rational required")
    return Q(x)


def valid(n, site, reg):
    need(type(n) is int and n in (2, 3, 4), "unsupported size")
    need(type(site) is int and -1 <= site < n, "invalid site")
    need(reg in REGIMES, "unsupported contract")


def support(reg):
    need(reg in REGIMES, "unsupported regime")
    if reg == "fixed":
        return ((Q(0), Q(0)),) * 2
    if reg == "narrow":
        return ((Q(1, 1200), Q(1, 800)), (Q(1, 60000000), Q(1, 40000000)))
    return ((Q(1, 2000), Q(1, 500)), (Q(1, 100000000), Q(1, 20000000)))


def domain(n, site, reg):
    valid(n, site, reg)
    return (
        *support(reg),
        (Q(100, 103), Q(100, 97)),
        (Q(0), Q(0)) if site == -1 else (Q(1, 4), Q(1, 3)),
    )


def point(n, site, reg, p):
    need(len(p) == 4, "invalid parameter dimension")
    a, b, s, z = map(rat, p)
    bounds = domain(n, site, reg)
    need(
        all(
            l <= v <= u
            for v, (l, u) in zip((a, b, s, z / s if s > 0 else Q(-1)), bounds)
        ),
        "parameter outside domain",
    )
    return a, b, s, z


@lru_cache(None)
def rows(n):
    valid(n, -1, "fixed")
    return tuple(
        (load, i, kind)
        for load in range(2)
        for i in range(n + 1)
        for kind in ("w", "theta")
    )


def subset(n, name):
    need(name in DESIGNS, "invalid design")
    return tuple(
        i
        for i, (l, j, k) in enumerate(rows(n))
        if (
            name == "full"
            or name == "force_all"
            and l == 0
            or name == "force_all_w"
            and l == 0
            and k == "w"
            or name == "tip_FM_w"
            and j == n
            and k == "w"
            or name == "tip_F_w"
            and l == 0
            and j == n
            and k == "w"
        )
    )


def check_rows(n, idx):
    need(
        len(set(idx)) == len(idx)
        and all(type(i) is int and 0 <= i < len(rows(n)) for i in idx),
        "invalid row subset",
    )
    return tuple(idx)


def errors(n, reg, idx):
    valid(n, -1, reg)
    check_rows(n, idx)
    ranges = ((-30, 50), (-40, 60)) if reg == "broad_noisy" else ((-2, 4), (-3, 5))
    return tuple(tuple(Q(v, 1000) for v in ranges[rows(n)[i][0]]) for i in idx)


@lru_cache(None)
def coefficients(n, site):
    valid(n, site, "fixed")
    result = []
    L = n * H
    for load, i, kind in rows(n):
        P, M = LOADS[load]
        x = i * H
        T = P * L + M
        # Integrals of (T-Pt) and t(T-Pt) over each upstream segment.
        terms = []
        for j in range(i):
            lo, hi = j * H, (j + 1) * H
            I0 = T * (hi - lo) - Q(P, 2) * (hi**2 - lo**2)
            I1 = Q(T, 2) * (hi**2 - lo**2) - Q(P, 3) * (hi**3 - lo**3)
            val = H * I0 if kind == "theta" else x * I0 - I1
            terms.append(val / Q((20 + j % 2) * 10**9))
        result.append(
            (
                Q(0 if kind == "theta" else P),
                Q(T * (H if kind == "theta" else x)),
                sum(terms, Q(0)),
                terms[site] if 0 <= site < i else Q(0),
            )
        )
    return tuple(result)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def response(n, site, reg, p):
    p = point(n, site, reg, p)
    return tuple(dot(c, p) for c in coefficients(n, site))


@lru_cache(None)
def vertices(n, site, reg):
    # (s,z) trapezoid vertices, z=s*d; affine image is exactly their convex hull.
    return tuple(
        dict.fromkeys((a, b, s, s * d) for a, b, s, d in product(*domain(n, site, reg)))
    )


@lru_cache(None)
def vertex_responses(n, site, reg):
    return tuple(response(n, site, reg, p) for p in vertices(n, site, reg))


def project(v, idx):
    return tuple(v[i] for i in idx)


def directional_bounds(vs, e, w):
    vals = [dot(v, w) for v in vs]
    low = sum((min(q * a, q * b) for q, (a, b) in zip(w, e, strict=True)), Q(0))
    high = sum((max(q * a, q * b) for q, (a, b) in zip(w, e, strict=True)), Q(0))
    return min(vals) + low, max(vals) + high


def common_reading(h, d, e):
    out = []
    for x, y, (a, b) in zip(h, d, e, strict=True):
        lo = max(x + a, y + a)
        hi = min(x + b, y + b)
        if lo > hi:
            return None
        out.append(lo)
    return tuple(out)
