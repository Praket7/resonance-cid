"""Exact affine joint-support certificates; floating LP proposes only."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product
import numpy as np
from scipy.optimize import linprog


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def rat(x):
    require(type(x) in (Q, int, str), "exact rational required")
    return Q(x)


def vec(x, k=None):
    require(
        isinstance(x, (tuple, list)) and (k is None or len(x) == k), "invalid vector"
    )
    return tuple(map(rat, x))


def dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), Q(0))


def strs(x):
    return [str(v) for v in x]


def projection(x, idx):
    return tuple(x[i] for i in idx)


def indices(idx, k):
    require(
        isinstance(idx, (tuple, list))
        and all(type(i) is int and 0 <= i < k for i in idx)
        and len(set(idx)) == len(idx),
        "bad rows",
    )
    return tuple(idx)


@dataclass(frozen=True)
class Error:
    center: tuple
    columns: tuple
    residual: tuple

    def __post_init__(self):
        c = vec(self.center)
        k = len(c)
        require(
            isinstance(self.columns, (tuple, list))
            and isinstance(self.residual, (tuple, list)),
            "bad error",
        )
        B = tuple(vec(v, k) for v in self.columns)
        R = tuple(vec(v, 2) for v in self.residual)
        require(len(R) == k and all(a <= b for a, b in R), "bad residual bounds")
        object.__setattr__(self, "center", c)
        object.__setattr__(self, "columns", B)
        object.__setattr__(self, "residual", R)

    def offset(self, z):
        z = vec(z, len(self.columns))
        require(all(abs(x) <= 1 for x in z), "outside latent support")
        return tuple(
            c + sum((t * v[i] for t, v in zip(z, self.columns, strict=True)), Q(0))
            for i, c in enumerate(self.center)
        )

    def project(self, idx):
        idx = indices(idx, len(self.center))
        return Error(
            projection(self.center, idx),
            tuple(projection(v, idx) for v in self.columns),
            projection(self.residual, idx),
        )

    def bounds(self, w):
        w = vec(w, len(self.center))
        c = dot(w, self.center)
        rad = sum((abs(dot(w, v)) for v in self.columns), Q(0))
        return (
            c
            - rad
            + sum(
                (min(x * a, x * b) for x, (a, b) in zip(w, self.residual, strict=True)),
                Q(0),
            ),
            c
            + rad
            + sum(
                (max(x * a, x * b) for x, (a, b) in zip(w, self.residual, strict=True)),
                Q(0),
            ),
        )

    def margins(self):
        return tuple(
            (
                c - sum(abs(v[i]) for v in self.columns) + a,
                c + sum(abs(v[i]) for v in self.columns) + b,
            )
            for i, (c, (a, b)) in enumerate(
                zip(self.center, self.residual, strict=True)
            )
        )


@dataclass(frozen=True)
class Image:
    points: tuple
    params: tuple
    error: Error

    def __post_init__(self):
        require(
            isinstance(self.error, Error)
            and isinstance(self.points, (tuple, list))
            and isinstance(self.params, (tuple, list))
            and len(self.points) == len(self.params) > 0,
            "invalid image",
        )
        ps = tuple(vec(x, len(self.error.center)) for x in self.points)
        vs = tuple(vec(x) for x in self.params)
        require(all(len(v) == len(vs[0]) for v in vs), "ragged parameters")
        object.__setattr__(self, "points", ps)
        object.__setattr__(self, "params", vs)

    def project(self, idx):
        return Image(
            tuple(projection(x, idx) for x in self.points),
            self.params,
            self.error.project(idx),
        )

    def bounds(self, w):
        a, b = self.error.bounds(w)
        v = [dot(p, w) for p in self.points]
        return min(v) + a, max(v) + b

    def expanded(self):
        # Exact vertices of the mechanical convex hull plus latent zonotope, sans residual.
        p = []
        v = []
        for z in product((-1, 1), repeat=len(self.error.columns)):
            off = self.error.offset(z)
            for x, t in zip(self.points, self.params, strict=True):
                p.append(tuple(a + b for a, b in zip(x, off, strict=True)))
                v.append(t + tuple(map(Q, z)))
        return p, v


def mix(w, v):
    return tuple(dot(w, x) for x in zip(*v, strict=True))


def normalized(weights):
    x = [Q(float(max(0, v))).limit_denominator(10**10) for v in weights]
    s = sum(x)
    return tuple(v / s for v in x) if s else None


def common(h, d, eh, ed):
    y = []
    for x, z, (a, b), (c, e) in zip(h, d, eh.residual, ed.residual, strict=True):
        lo = max(x + a, z + c)
        hi = min(x + b, z + e)
        if lo > hi:
            return None
        y.append(lo)
    return tuple(y)


def rational_active(A, b, approx):
    """RREF with approximate free values; accepts only exact feasibility downstream."""
    M = [list(row) + [v] for row, v in zip(A, b, strict=True)]
    n = len(approx)
    piv = []
    r = 0
    for j in range(n):
        k = next((i for i in range(r, len(M)) if M[i][j]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        z = M[r][j]
        M[r] = [x / z for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][j]:
                z = M[i][j]
                M[i] = [a - z * b for a, b in zip(M[i], M[r], strict=True)]
        piv.append(j)
        r += 1
    if any(not any(row[:-1]) and row[-1] for row in M):
        return None
    x = [Q(float(v)).limit_denominator(10**9) for v in approx]
    for i, j in reversed(list(enumerate(piv))):
        x[j] = M[i][-1] - sum((M[i][k] * x[k] for k in range(n) if k != j), Q(0))
    return tuple(x)


def solve(H, D):
    k = len(H.error.center)
    require(k == len(D.error.center), "dimension mismatch")

    def sep(w, method):
        lo, _ = H.bounds(w)
        _, hi = D.bounds(w)
        if lo > hi:
            return dict(status="SEPARATED", method=method, w=strs(w), gap=str(lo - hi))

    for j, s in product(range(k), (-1, 1)):
        r = sep(tuple(Q(s if i == j else 0) for i in range(k)), "marginal")
        if r:
            return r
    hp, hv = H.expanded()
    dp, dv = D.expanded()
    nh, nd = len(hp), len(dp)

    def coll(a, b, method):
        if (
            a is None
            or b is None
            or min(a) < 0
            or min(b) < 0
            or sum(a) != 1
            or sum(b) != 1
        ):
            return None
        y = common(mix(a, hp), mix(b, dp), H.error, D.error)
        if y is None:
            return None
        h = mix(a, hv)
        d = mix(b, dv)
        n = len(H.params[0])
        m = len(D.params[0])
        return dict(
            status="COLLISION",
            method=method,
            healthy=strs(h[:n]),
            damaged=strs(d[:m]),
            zh=strs(h[n:]),
            zd=strs(d[m:]),
            reading=strs(y),
        )

    r = coll((Q(1, nh),) * nh, (Q(1, nd),) * nd, "center")
    if r:
        return r
    hf, df = np.array(hp, float), np.array(dp, float)
    plus = np.array(
        [
            float(b - a)
            for (a, _), (_, b) in zip(H.error.residual, D.error.residual, strict=True)
        ]
    )
    minus = np.array(
        [
            float(b - a)
            for (_, b), (a, _) in zip(H.error.residual, D.error.residual, strict=True)
        ]
    )
    A = np.vstack(
        (
            np.c_[-hf, hf, np.ones(nh), np.zeros(nh)],
            np.c_[df, -df, np.zeros(nd), -np.ones(nd)],
            np.r_[np.ones(2 * k), 0, 0][None, :],
        )
    )
    p = linprog(
        np.r_[plus, minus, -1, 1],
        A_ub=A,
        b_ub=np.r_[np.zeros(nh + nd), 1],
        bounds=[(0, None)] * (2 * k) + [(None, None)] * 2,
        method="highs",
    )
    if p.success:
        w = tuple(
            Q(float(x)).limit_denominator(10**9) for x in p.x[:k] - p.x[k : 2 * k]
        )
        r = sep(w, "joint_direction")
        if r:
            return r
    diff = tuple(tuple(v[i] for v in hp) + tuple(-v[i] for v in dp) for i in range(k))
    # h-d <= Dupper-Hlower; h-d >= Dlower-Hupper.
    ub = tuple(
        b - a for (a, _), (_, b) in zip(H.error.residual, D.error.residual, strict=True)
    )
    lb = tuple(
        a - b for (_, b), (a, _) in zip(H.error.residual, D.error.residual, strict=True)
    )
    eq = ((Q(1),) * nh + (Q(0),) * nd, (Q(0),) * nh + (Q(1),) * nd)
    B = np.array(diff, float)
    eqf = np.array(eq, float)
    p = linprog(
        np.r_[np.zeros(nh + nd), -1],
        A_ub=np.vstack((np.c_[B, np.ones(k)], np.c_[-B, np.ones(k)])),
        b_ub=np.array(ub + tuple(-x for x in lb), float),
        A_eq=np.c_[eqf, np.zeros(2)],
        b_eq=[1, 1],
        bounds=[(0, 1)] * (nh + nd) + [(None, None)],
        method="highs",
    )
    if p.success:
        r = coll(normalized(p.x[:nh]), normalized(p.x[nh : nh + nd]), "joint_point")
        if r:
            return r
        # Feasibility LP and exact active-face reconstruction, important for zero residual.
        p = linprog(
            np.zeros(nh + nd),
            A_ub=np.vstack((B, -B)),
            b_ub=np.array(ub + tuple(-x for x in lb), float),
            A_eq=eqf,
            b_eq=[1, 1],
            bounds=[(0, 1)] * (nh + nd),
            method="highs",
        )
        if p.success:
            for tol in (1e-8, 1e-6, 1e-4):
                active = [i for i, v in enumerate(p.x) if v > 1e-10]
                A = [tuple(row[i] for i in active) for row in eq]
                b = [Q(1), Q(1)]
                for row, l, u, fx in zip(diff, lb, ub, B @ p.x, strict=True):
                    if l == u or abs(fx - float(l)) <= tol:
                        A.append(tuple(row[i] for i in active))
                        b.append(l)
                    elif abs(fx - float(u)) <= tol:
                        A.append(tuple(row[i] for i in active))
                        b.append(u)
                x = rational_active(A, b, p.x[active])
                if x is None:
                    continue
                weights = [Q(0)] * (nh + nd)
                for i, v in zip(active, x, strict=True):
                    weights[i] = v
                r = coll(tuple(weights[:nh]), tuple(weights[nh:]), "active_exact")
                if r:
                    return r
    return dict(status="UNKNOWN", method="unverified")
