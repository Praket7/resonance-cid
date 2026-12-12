"""Rational small displacement models; all matrices in consistent kN/m units."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import numpy as np

TOPO = ("truss", "frame")
SITES = {"truss": (1, 3, 4), "frame": (0, 1, 2)}
PROFILES = ("independent", "common")


def mat(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def mv(a, b):
    return tuple(dot(r, b) for r in a)


def mm(a, b):
    return tuple(tuple(dot(r, c) for c in zip(*b)) for r in a)


def freeze(a):
    return tuple(map(tuple, a))


def inverse(a):
    n = len(a)
    A = [list(r) + [Q(i == j) for j in range(n)] for i, r in enumerate(a)]
    for j in range(n):
        k = next(i for i in range(j, n) if A[i][j])
        A[j], A[k] = A[k], A[j]
        p = A[j][j]
        A[j] = [v / p for v in A[j]]
        for i in range(n):
            if i != j and A[i][j]:
                c = A[i][j]
                A[i] = [x - c * y for x, y in zip(A[i], A[j])]
    return freeze(r[n:] for r in A)


def spd(a):
    A = [list(r) for r in a]
    for k in range(len(A)):
        p = A[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, len(A)):
            for j in range(k + 1, len(A)):
                A[i][j] -= A[i][k] * A[k][j] / p
    return True


def outer(v, k):
    return freeze([k * x * y for y in v] for x in v)


def add(*terms):
    return freeze(
        [sum(a[i][j] for a in terms) for j in range(len(terms[0]))]
        for i in range(len(terms[0]))
    )


def mul(a, t):
    return freeze([t * x for x in r] for r in a)


def unit(n, i):
    return tuple(Q(j == i) for j in range(n))


@lru_cache(None)
def structure(t):
    if t not in TOPO:
        raise ValueError("topology")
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
    el = []
    for j, (a, b) in enumerate(edges):
        dx = xy[b][0] - xy[a][0]
        dy = xy[b][1] - xy[a][1]
        L2 = dx * dx + dy * dy
        if d == 2:
            v = [Q(0)] * n
            for k, x in enumerate((dx, dy)):
                v[2 * a + k] = -Q(x)
                v[2 * b + k] = Q(x)
            el.append(outer(v, Q(100 + 10 * j, L2)))
            continue
        L = Q(2)
        c = Q(dx, 2)
        s = Q(dy, 2)
        ax = [Q(0)] * n
        v = [Q(0)] * n
        ra = unit(n, d * a + 2)
        rb = unit(n, d * b + 2)
        for k, x in enumerate((c, s)):
            ax[d * a + k] = -x
            ax[d * b + k] = x
        # Local transverse displacement difference v_b-v_a, rigid rotation yields L*theta.
        for k, x in enumerate((-s, c)):
            v[d * a + k] = -x
            v[d * b + k] = x
        shear = tuple(x / L - (y + z) / 2 for x, y, z in zip(v, ra, rb))
        bend = tuple(y - z for y, z in zip(ra, rb))
        el.append(
            add(
                outer(ax, Q(240 + 20 * j) / L),
                outer(shear, 12 * Q(36 + 4 * j) / L),
                outer(bend, Q(36 + 4 * j) / L),
            )
        )
    H = add(*(outer(unit(n, d * i), Q(180)) for i in (0, 1)))
    V = add(*(outer(unit(n, d * i + 1), Q(240)) for i in (0, 1)))
    F = (
        add(*(outer(unit(n, d * i + 2), Q(60)) for i in (0, 1)))
        if d == 3
        else freeze(mat(n))
    )
    lower = add(mul(add(*el), Q(72, 100)), mul(H, Q(9, 10)), mul(V, Q(9, 10)), F)
    assert spd(lower)
    loads = (unit(n, 3 * d), tuple(-x for x in unit(n, 2 * d + 1)))
    rows = tuple(
        (l, i, k) for l in (0, 1) for i in range(4) for k in range(2 if i < 2 else d)
    )
    return el, H, V, F, loads, rows


@lru_cache(None)
def family(t, j):
    if j != -1 and j not in SITES[t]:
        raise ValueError("site")
    el, H, V, F, _, _ = structure(t)
    E = add(*el)
    K = add(E, H, V, F) if j == -1 else add(E, H, V, F, mul(el[j], -Q(9, 40)))
    terms = (mul(E, Q(3, 100)), mul(H, Q(1, 10)), mul(V, Q(1, 10)))
    if j != -1:
        terms += (mul(el[j], -Q(1, 40)),)
    return K, terms


def root(t, j):
    return ((Q(-1), Q(1)),) * len(family(t, j)[1])


def matrix(t, j, p):
    K, terms = family(t, j)
    return add(K, *(mul(a, v) for a, v in zip(terms, p, strict=True)))


def readrows(t, U):
    d = 2 if t == "truss" else 3
    return tuple(1000 * U[l][d * i + k] for l, i, k in structure(t)[5])


@lru_cache(maxsize=32768)
def response(t, j, p):
    R = inverse(matrix(t, j, p))
    return readrows(t, [mv(R, f) for f in structure(t)[4]])


@lru_cache(None)
def numeric(t, j):
    K, T = family(t, j)
    return np.array(K, float), np.array(T, float), np.array(structure(t)[4], float).T


def fast(t, j, p):
    K, T, F = numeric(t, j)
    p = np.asarray(p, float)
    A = K + np.einsum("...j,jkl->...kl", p, T)
    U = np.linalg.solve(A, np.broadcast_to(F, A.shape[:-2] + F.shape))
    d = 2 if t == "truss" else 3
    return np.stack(
        [1000 * U[..., d * i + k, l] for l, i, k in structure(t)[5]], axis=-1
    )


def subset(t, name):
    rows = structure(t)[5]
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
    return tuple(
        i for i, (l, n, k) in enumerate(structure(t)[5]) if mask >> (4 * l + n) & 1
    )


def cost(mask, obj):
    return sum(1 if obj == "count" else 2 + (i >= 4) for i in range(8) if mask >> i & 1)


def error(t, profile, width=Q(1)):
    from research.stage44b3.joint import Error

    rows = structure(t)[5]
    a = tuple(Q(4 + l, 100) for l, _, _ in rows)
    c = (Q(1, 100),) * len(rows)
    if profile == "independent":
        return Error(c, (), tuple((-x * width, x * width) for x in a))
    if profile != "common":
        raise ValueError("profile")
    cols = tuple(
        tuple(
            (x - Q(1, 100)) * width if l == k else Q(0) for x, (l, _, _) in zip(a, rows)
        )
        for k in (0, 1)
    )
    return Error(c, cols, ((-width / 100, width / 100),) * len(rows))
