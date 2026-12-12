"""Fresh qualification geometries, independent of B6 response populations."""

from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from research.stage44b6.model import (
    mat,
    dot,
    mv,
    mm,
    freeze,
    inverse,
    spd,
    outer,
    add,
    mul,
    unit,
)
from research.stage44b3.joint import Error

TOPO = ("warren", "two_bay")
SITES = {"warren": (2, 4, 5), "two_bay": (0, 3, 4)}
PROFILES = ("independent", "common")


def dof(t):
    return 2 if t == "warren" else 3


def geometry(t):
    if t == "warren":
        return (
            ((0, 0), (6, 0), (3, 0), (0, 4), (6, 4)),
            ((0, 2), (2, 1), (0, 3), (1, 4), (3, 4), (2, 3), (2, 4)),
            (0, 1, 2),
        )
    if t == "two_bay":
        return (
            ((0, 0), (2, 0), (5, 0), (0, 2), (2, 2), (5, 2)),
            ((0, 3), (1, 4), (2, 5), (3, 4), (4, 5)),
            (0, 1, 2),
        )
    raise ValueError("topology")


@lru_cache(None)
def structure(t):
    xy, edges, bases = geometry(t)
    d = dof(t)
    n = d * len(xy)
    els = []
    for j, (a, b) in enumerate(edges):
        dx = xy[b][0] - xy[a][0]
        dy = xy[b][1] - xy[a][1]
        if d == 2:
            v = [Q(0)] * n
            for k, x in enumerate((dx, dy)):
                v[d * a + k] = -Q(x)
                v[d * b + k] = Q(x)
            els.append(outer(v, Q(135 + 13 * j, dx * dx + dy * dy)))
            continue
        L = Q(abs(dx) + abs(dy))
        c = dx / L
        s = dy / L
        ax = [Q(0)] * n
        tr = [Q(0)] * n
        ra = unit(n, d * a + 2)
        rb = unit(n, d * b + 2)
        for k, x in enumerate((c, s)):
            ax[d * a + k] = -x
            ax[d * b + k] = x
        for k, x in enumerate((-s, c)):
            tr[d * a + k] = -x
            tr[d * b + k] = x
        shear = tuple(x / L - (y + z) / 2 for x, y, z in zip(tr, ra, rb))
        bend = tuple(y - z for y, z in zip(ra, rb))
        els.append(
            add(
                outer(ax, Q(310 + 30 * j) / L),
                outer(shear, 12 * Q(52 + 7 * j) / L),
                outer(bend, Q(52 + 7 * j) / L),
            )
        )
    # Asymmetric springs at the three base nodes.
    H = add(*(outer(unit(n, d * i), Q(210 + 45 * i)) for i in bases))
    V = add(*(outer(unit(n, d * i + 1), Q(310 - 35 * i)) for i in bases))
    F = (
        add(*(outer(unit(n, d * i + 2), Q(75 + 15 * i)) for i in bases))
        if d == 3
        else freeze(mat(n))
    )
    # Two static load cases.
    f1 = list(unit(n, d * 3))
    f1[d * (len(xy) - 1) + 1] = -Q(1, 3)
    f2 = list(unit(n, d * (len(xy) - 1) + 1))
    f2 = [-Q(3, 2) * x for x in f2]
    f2[d * 3] = Q(1, 4)
    rows = tuple(
        (l, i, k)
        for l in (0, 1)
        for i in range(len(xy))
        for k in range(2 if i in bases else d)
    )
    assert spd(add(mul(add(*els), Q(71, 100)), mul(H, Q(22, 25)), mul(V, Q(22, 25)), F))
    return els, H, V, F, (tuple(f1), tuple(f2)), rows


@lru_cache(None)
def family(t, j):
    if j != -1 and j not in SITES[t]:
        raise ValueError("site")
    els, H, V, F, _, _ = structure(t)
    E = add(*els)
    K = add(E, H, V, F) if j == -1 else add(E, H, V, F, mul(els[j], -Q(9, 40)))
    terms = (mul(E, Q(1, 25)), mul(H, Q(3, 25)), mul(V, Q(3, 25)))
    if j >= 0:
        terms += (mul(els[j], -Q(1, 40)),)
    return K, terms


def root(t, j):
    return ((Q(-1), Q(1)),) * len(family(t, j)[1])


def matrix(t, j, p):
    K, T = family(t, j)
    return add(K, *(mul(A, v) for A, v in zip(T, p, strict=True)))


def relative_bound(t, j, box):
    c = tuple((a + b) / 2 for a, b in box)
    r = tuple((b - a) / 2 for a, b in box)
    z = [
        r[0] / 25 / (1 + c[0] / 25),
        3 * r[1] / 25 / (1 + 3 * c[1] / 25),
        3 * r[2] / 25 / (1 + 3 * c[2] / 25),
    ]
    if j >= 0:
        z.append((r[0] / 25 + r[3] / 40) / (1 + c[0] / 25 - Q(9, 40) - c[3] / 40))
    return max(z)


def readrows(t, U):
    return tuple(1000 * U[l][dof(t) * i + k] for l, i, k in structure(t)[5])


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
    d = dof(t)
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
        return tuple(i for i, (l, n, k) in enumerate(rows) if l == 0 and n >= 3)
    if name == "full":
        return tuple(range(len(rows)))
    raise ValueError("design")


def groups(t):
    return 2 * len(geometry(t)[0])


def maskrows(t, mask):
    N = len(geometry(t)[0])
    return tuple(
        i for i, (l, n, k) in enumerate(structure(t)[5]) if mask >> (N * l + n) & 1
    )


def cost(t, mask, obj):
    N = len(geometry(t)[0])
    return sum(
        1 if obj == "count" else 2 + (i >= N) for i in range(2 * N) if mask >> i & 1
    )


def error(t, p, width=Q(1)):
    rows = structure(t)[5]
    a = tuple(Q(3 + l, 100) for l, _, _ in rows)
    c = tuple(Q(-1 if l == 0 else 2, 100) for l, _, _ in rows)
    if p == "independent":
        return Error(c, (), tuple((-x * width, x * width) for x in a))
    if p != "common":
        raise ValueError("profile")
    cols = tuple(
        tuple(
            (x - Q(1, 100)) * width if l == k else Q(0) for x, (l, _, _) in zip(a, rows)
        )
        for k in (0, 1)
    )
    return Error(c, cols, ((-width / 100, width / 100),) * len(rows))
