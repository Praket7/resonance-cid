"""Verified second-order response enclosure and adaptive cover. Model API is explicit."""

from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from itertools import product
from heapq import heappush, heappop
from collections import Counter
import numpy as np
from scipy.optimize import linprog, least_squares
from research.stage44b3.joint import Error


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def mv(A, x):
    return tuple(dot(r, x) for r in A)


def mm(A, B):
    return tuple(tuple(dot(r, c) for c in zip(*B)) for r in A)


def add(*A):
    return tuple(tuple(sum(v) for v in zip(*r)) for r in zip(*A))


def mul(A, s):
    return tuple(tuple(s * x for x in r) for r in A)


def ab(A):
    return tuple(tuple(abs(x) for x in r) for r in A)


def vadd(*x):
    return tuple(sum(v) for v in zip(*x))


def mid(b):
    return tuple((a + c) / 2 for a, c in b)


def rad(b):
    return tuple((c - a) / 2 for a, c in b)


def sqrtup(x):
    if x < 0:
        raise ValueError("negative energy")
    # Round the square root outward to a rational bound.
    s = 10**12
    return (
        Q(isqrt((x.numerator * s * s + x.denominator - 1) // x.denominator) + 1, s)
        if x
        else Q(0)
    )


def point_error(y):
    return Error((Q(0),) * len(y), (), ((Q(0), Q(0)),) * len(y))


def check_domain(box, root):
    return len(box) == len(root) and all(
        a <= x <= y <= b for (x, y), (a, b) in zip(box, root)
    )


class Engine:
    def __init__(self, model, config=None):
        self.m = model
        self.config = config or dict(nodes=511, depth=20, order=2)
        self.cache = {}

    def enclosure(self, t, j, box):
        key = (t, j, box)
        if key in self.cache:
            return self.cache[key]
        m = self.m
        if not check_domain(box, m.root(t, j)):
            raise ValueError("outside box")
        c = mid(box)
        r = rad(box)
        K = m.matrix(t, j, c)
        R = m.inverse(K)
        _, T = m.family(t, j)
        B = tuple(mul(mm(R, A), v) for A, v in zip(T, r))
        U = add(*(ab(A) for A in B))
        q = max(sum(row) for row in U)
        # Loewner relative norm bound from declared PSD element coefficients.
        rho = m.relative_bound(t, j, box)
        if not 0 <= rho < 1:
            raise ValueError("bad energy bound")
        f = m.structure(t)[4]
        u = tuple(mv(R, x) for x in f)
        linear = tuple(tuple(tuple(-z for z in mv(A, x)) for x in u) for A in B)
        diag = tuple(tuple(mv(A, mv(A, x)) for x in u) for A in B)
        cross = tuple(
            tuple(vadd(mv(A, mv(C, x)), mv(C, mv(A, x))) for x in u)
            for i, A in enumerate(B)
            for C in B[i + 1 :]
        )
        center = vadd(
            m.readrows(t, u), *(tuple(z / 2 for z in m.readrows(t, x)) for x in diag)
        )
        G = (
            tuple(m.readrows(t, x) for x in linear)
            + tuple(tuple(z / 2 for z in m.readrows(t, x)) for x in diag)
            + tuple(m.readrows(t, x) for x in cross)
        )
        # |tail| <= (I-U)^-1 U^3 |u0|, checked positive supersolution, and energy tail.
        D = len(K)
        I = tuple(tuple(Q(i == j) for j in range(D)) for i in range(D))
        tail_factor = rho**3 / (1 - rho)
        comp = []
        for x in u:
            v = tuple(map(abs, x))
            for _ in range(3):
                v = mv(U, v)
            z = None
            if q < 1:
                # exact nonnegative supersolution using finite monotone iteration
                top = max(v) / (1 - q)
                z = (top,) * D
                for _ in range(8):
                    z = tuple(min(a, b) for a, b in zip(z, vadd(v, mv(U, z))))
                if any(a < b for a, b in zip(z, vadd(v, mv(U, z)))):
                    raise AssertionError("supersolution")
            comp.append(z)
        energy = tuple(dot(ff, x) for ff, x in zip(f, u))
        rr = []
        rows = m.structure(t)[5]
        dim = D // 4 if t in ("truss", "frame") else m.dof(t)
        for l, i, k in rows:
            a = dim * i + k
            v = sqrtup(R[a][a] * energy[l]) * tail_factor
            rr.append(1000 * min(v, comp[l][a]) if comp[l] is not None else 1000 * v)
        out = (
            center,
            G,
            tuple(rr),
            R,
            energy,
            tail_factor,
            tuple(comp),
            tuple(m.readrows(t, x) for x in linear),
        )
        self.cache[key] = out
        return out

    def projected(self, t, j, box, idx, e):
        c, G, r, *_ = self.enclosure(t, j, box)
        center = tuple(c[i] + e.center[k] for k, i in enumerate(idx))
        cols = tuple(tuple(g[i] for i in idx) for g in G) + e.columns
        rem = tuple((a - r[i], b + r[i]) for i, (a, b) in zip(idx, e.residual))
        return center, cols, rem

    def bounds(self, t, j, box, idx, e, w):
        c, G, r, R, energy, fac, comp, _ = self.enclosure(t, j, box)
        center = dot(tuple(c[i] for i in idx), w)
        z = sum(abs(dot(tuple(g[i] for i in idx), w)) for g in G)
        # Direct adjoint energy bound for the tail in w direction, separate load blocks.
        rows = self.m.structure(t)[5]
        dim = len(R) // 4 if t in ("truss", "frame") else self.m.dof(t)
        tails = []
        for l, eng in enumerate(energy):
            v = [Q(0)] * len(R)
            for x, i in zip(w, idx):
                ll, n, k = rows[i]
                if ll == l:
                    v[dim * n + k] += 1000 * x
            a = sqrtup(dot(v, mv(R, v)) * eng) * fac
            if comp[l] is not None:
                a = min(a, dot(tuple(map(abs, v)), comp[l]))
            tails.append(a)
        tail = min(sum(tails), sum(abs(x) * r[i] for x, i in zip(w, idx)))
        lo, hi = e.bounds(w)
        return center - z - tail + lo, center + z + tail + hi

    def direction(self, t, h, d, hb, db, idx, eh, ed, y, prior=()):
        H = self.projected(t, h, hb, idx, eh)
        D = (
            (tuple(y), (), ((Q(0), Q(0)),) * len(y))
            if d is None
            else self.projected(t, d, db, idx, ed)
        )
        k = len(idx)
        if not k:
            return None, 0.0

        def check(w):
            if not any(w):
                return None
            lo, _ = self.bounds(t, h, hb, idx, eh, w)
            hi = dot(y, w) if d is None else self.bounds(t, d, db, idx, ed, w)[1]
            if lo > hi:
                return dict(kind="separated", w=list(map(str, w)), gap=str(lo - hi))

        # Floating point proposes directions. Rational bounds certify them.
        center = np.array(H[0], float) - np.array(D[0], float)
        res = [(a - d, b - c) for (a, b), (c, d) in zip(H[2], D[2])]
        center += np.array([float((a + b) / 2) for a, b in res])
        R = np.array([float((b - a) / 2) for a, b in res])
        G = np.array(H[1] + D[1], float).reshape(-1, k)
        for w in prior:
            z = check(w)
            if z:
                return z, 0.0
        margin = np.abs(center) - R - np.abs(G).sum(axis=0)
        for i in np.argsort(-margin):
            if margin[i] <= 0:
                break
            w = tuple(
                Q((1 if center[i] >= 0 else -1) if j == i else 0) for j in range(k)
            )
            z = check(w)
            if z:
                return z, 0.0
        n = len(G)
        A = np.vstack(
            (
                np.c_[G, -G, -np.eye(n)],
                np.c_[-G, G, -np.eye(n)],
                np.r_[np.ones(2 * k), np.zeros(n)][None, :],
            )
        )
        p = linprog(
            np.r_[R - center, R + center, np.ones(n)],
            A_ub=A,
            b_ub=np.r_[np.zeros(2 * n), 1],
            bounds=(0, None),
            method="highs",
        )
        if p.success:
            w = tuple(
                Q(float(x)).limit_denominator(10**7) for x in p.x[:k] - p.x[k : 2 * k]
            )
            z = check(w)
            if z:
                return z, 0.0
        # Propose a second direction without the tail penalty.
        # Check it against the complete enclosure before accepting it.
        G0 = np.array(H[1] + D[1], float).reshape(-1, k)
        residual = np.array([float((b - a) / 2) for a, b in eh.residual]) + np.array(
            [float((b - a) / 2) for a, b in ed.residual]
        )
        p2 = linprog(
            np.r_[residual - center, residual + center, np.ones(n)],
            A_ub=A,
            b_ub=np.r_[np.zeros(2 * n), 1],
            bounds=(0, None),
            method="highs",
        )
        if p2.success:
            w2 = tuple(
                Q(float(x)).limit_denominator(10**7) for x in p2.x[:k] - p2.x[k : 2 * k]
            )
            z = check(w2)
            if z:
                return z, 0.0
        # Queue priority uses the ratio of signal to enclosure width.
        return None, float(np.max(np.abs(center) / (R + np.abs(G).sum(axis=0) + 1e-12)))

    def witness(self, t, h, d, hb, db, idx, eh, ed, y):
        m = self.m
        nh = len(hb)
        nd = len(db)
        kh = len(eh.columns)
        kd = len(ed.columns)
        bounds = hb + db + ((Q(-1), Q(1)),) * (kh + kd)

        def exact(x):
            p = tuple(
                min(b, max(a, Q(float(v)).limit_denominator(10**8)))
                for v, (a, b) in zip(x, bounds, strict=True)
            )
            ph = p[:nh]
            pd = p[nh : nh + nd]
            zh = p[nh + nd : nh + nd + kh]
            zd = p[nh + nd + kh :]
            a = m.response(t, h, ph)
            b = tuple(y) if d is None else tuple(m.response(t, d, pd)[i] for i in idx)
            ah = eh.offset(zh)
            ad = ed.offset(zd)
            obs = []
            for k, i in enumerate(idx):
                l, u = eh.residual[k]
                v, w = ed.residual[k]
                lo = max(a[i] + ah[k] + l, b[k] + ad[k] + v)
                hi = min(a[i] + ah[k] + u, b[k] + ad[k] + w)
                if lo > hi:
                    return None
                obs.append(str(lo))
            return dict(
                kind="collision",
                ph=list(map(str, ph)),
                pd=list(map(str, pd)),
                zh=list(map(str, zh)),
                zd=list(map(str, zd)),
                reading=obs,
            )

        center = np.array(mid(hb) + mid(db) + (Q(0),) * (kh + kd), float)

        # For row-sparse shared errors, reconstruct exact latent intersections for
        # a fixed original mechanical point. In particular, closed support faces
        # must not be lost because a floating optimizer stops just inside a face.
        def latent_point(ph, pd):
            a = m.response(t, h, ph)
            b = tuple(y) if d is None else tuple(m.response(t, d, pd)[i] for i in idx)
            if d is not None and eh.columns != ed.columns:
                return None
            cols = eh.columns
            lim = Q(1) if d is None else Q(2)
            L = [-lim] * len(cols)
            U = [lim] * len(cols)
            for k, i in enumerate(idx):
                delta = a[i] - b[k] + eh.center[k] - ed.center[k]
                lo = ed.residual[k][0] - eh.residual[k][1] - delta
                hi = ed.residual[k][1] - eh.residual[k][0] - delta
                ids = [j for j, c in enumerate(cols) if c[k]]
                if not ids:
                    if not lo <= 0 <= hi:
                        return None
                elif len(ids) == 1:
                    j = ids[0]
                    v = cols[j][k]
                    aa, bb = sorted((lo / v, hi / v))
                    L[j] = max(L[j], aa)
                    U[j] = min(U[j], bb)
                    if L[j] > U[j]:
                        return None
                else:
                    return None
            z = tuple((a + b) / 2 for a, b in zip(L, U))
            zh = z if d is None else tuple(v / 2 for v in z)
            zd = () if d is None else tuple(-v / 2 for v in z)
            # Keep reconstructed latents rational.
            ah = eh.offset(zh)
            ad = ed.offset(zd)
            obs = []
            for k, i in enumerate(idx):
                l, u = eh.residual[k]
                v, w = ed.residual[k]
                lo = max(a[i] + ah[k] + l, b[k] + ad[k] + v)
                hi = min(a[i] + ah[k] + u, b[k] + ad[k] + w)
                if lo > hi:
                    return None
                obs.append(str(lo))
            return dict(
                kind="collision",
                ph=list(map(str, ph)),
                pd=list(map(str, pd)),
                zh=list(map(str, zh)),
                zd=list(map(str, zd)),
                reading=obs,
            )

        if d is None:
            # Test exact structural corners before numerical search.

            for ph in product(*(tuple(dict.fromkeys(v)) for v in hb)):
                r = latent_point(ph, ())
                if r:
                    return r
        r = exact(center)
        if r:
            return r
        c = np.array(eh.center, float) - np.array(ed.center, float)
        Bh = np.array(eh.columns, float).reshape(kh, len(idx))
        Bd = np.array(ed.columns, float).reshape(kd, len(idx))
        lo = np.array(
            [float(v - u) for (_, u), (v, _) in zip(eh.residual, ed.residual)]
        )
        hi = np.array(
            [float(w - l) for (l, _), (_, w) in zip(eh.residual, ed.residual)]
        )
        bds = np.array(bounds, float)

        def fun(x):
            a = m.fast(t, h, x[:nh])[list(idx)]
            b = (
                np.array(y, float)
                if d is None
                else m.fast(t, d, x[nh : nh + nd])[list(idx)]
            )
            v = a - b + c + x[nh + nd : nh + nd + kh] @ Bh - x[nh + nd + kh :] @ Bd
            s = (hi - lo) * 0.02
            return np.maximum(v - hi + s, 0) + np.minimum(v - lo - s, 0)

        try:
            s = least_squares(
                fun,
                center,
                bounds=(bds[:, 0], bds[:, 1]),
                max_nfev=60,
                ftol=1e-10,
                gtol=1e-10,
                xtol=1e-10,
            )
            r = exact(s.x)
            if r:
                return r
            # Snap close coordinates to exact faces; test with exact latent feasibility.
            for den in (10**8, 10**5, 1000, 100, 10, 2):
                p = tuple(
                    min(b, max(a, Q(float(v)).limit_denominator(den)))
                    for v, (a, b) in zip(s.x, bounds)
                )
                for tol in (0.0, 1e-7, 1e-5, 1e-3):
                    z = tuple(
                        a
                        if abs(float(x - a)) <= tol
                        else b
                        if abs(float(b - x)) <= tol
                        else x
                        for x, (a, b) in zip(p, bounds)
                    )
                    r = latent_point(z[:nh], z[nh : nh + nd])
                    if r:
                        return r
            return None
        except (ValueError, np.linalg.LinAlgError):
            return None

    def decide(self, t, h, d, idx, eh, ed=None, y=None, budget=None):
        m = self.m
        idx = tuple(idx)
        budget = budget or self.config["nodes"]
        if d is None:
            ed = point_error(y)
        hb = m.root(t, h)
        db = () if d is None else m.root(t, d)
        tree = {"kind": "unknown"}
        queue = []
        seq = 0
        nodes = 0
        directions = []
        heappush(queue, (0.0, seq, tree, hb, db, 0))
        while queue and nodes < budget:
            _, _, node, a, b, depth = heappop(queue)
            nodes += 1
            sep, priority = self.direction(
                t, h, d, a, b, idx, eh, ed, y, tuple(directions[-3:])
            )
            if sep:
                node.clear()
                node.update(sep)
                directions.append(tuple(map(Q, sep["w"])))
                continue
            if depth == 0 or depth % 4 == 0:
                w = self.witness(t, h, d, a, b, idx, eh, ed, y)
                if w:
                    return dict(status="COLLISION", nodes=nodes, tree=w)
            if depth >= self.config["depth"]:
                continue
            # Split the parameter with the largest projected linear contribution.
            choices = []
            for side, j, box in (("h", h, a), ("d", d, b)):
                if j is None:
                    continue
                G = self.enclosure(t, j, box)[-1]
                for i, g in enumerate(G):
                    score = sum(float(abs(g[k])) for k in idx)
                    choices.append((score, side, i))
            _, side, i = max(choices)
            box = a if side == "h" else b
            l, u = box[i]
            c = (l + u) / 2
            children = [{"kind": "unknown"}, {"kind": "unknown"}]
            node.clear()
            node.update(kind="split", side=side, i=i, children=children)
            for child, z in zip(children, ((l, c), (c, u))):
                B = box[:i] + (z,) + box[i + 1 :]
                seq += 1
                heappush(
                    queue,
                    (
                        -priority,
                        seq,
                        child,
                        B if side == "h" else a,
                        B if side == "d" else b,
                        depth + 1,
                    ),
                )

        def state(x):
            return (
                (
                    "SEPARATED"
                    if all(state(c) == "SEPARATED" for c in x["children"])
                    else "UNKNOWN"
                )
                if x["kind"] == "split"
                else x["kind"].upper()
            )

        return dict(status=state(tree), nodes=nodes, tree=tree)
