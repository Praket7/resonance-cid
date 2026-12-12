"""Verified nonlinear inclusion, exact original witnesses, finite covering tree."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from scipy.optimize import least_squares
import numpy as np
from research.stage44b3.joint import Image, Error, solve
from research.stage44b6 import model as m

BUDGET = 15
DEPTH = 4


def mid(b):
    return tuple((x + y) / 2 for x, y in b)


def rad(b):
    return tuple((y - x) / 2 for x, y in b)


def norm(A):
    return max(sum(map(abs, r)) for r in A)


@lru_cache(maxsize=2048)
def enclose(t, j, box):
    c = mid(box)
    r = rad(box)
    K, T = m.family(t, j)
    R = m.inverse(m.matrix(t, j, c))
    RT = [m.mul(m.mm(R, A), v) for A, v in zip(T, r)]
    U = m.add(*(m.freeze([abs(x) for x in row] for row in A) for A in RT))
    q = norm(U)
    if q >= 1:
        return None
    f = m.structure(t)[4]
    u = [m.mv(R, a) for a in f]
    G = [m.readrows(t, [tuple(-x for x in m.mv(A, b)) for b in u]) for A in RT]
    # Uniform norm bound on (I+R Delta)^-1 (R Delta)^2 u0.
    e = [max(m.mv(U, m.mv(U, tuple(map(abs, b))))) / (1 - q) for b in u]
    rem = tuple(1000 * e[l] for l, _, _ in m.structure(t)[5])
    return m.readrows(t, u), tuple(G), rem, q


def image(t, j, box, idx, e):
    z = enclose(t, j, box)
    if z is None:
        return None
    c, G, rem, q = z
    points = []
    pars = []
    for signs in product((-1, 1), repeat=len(box)):
        points.append(
            tuple(c[i] + sum(s * g[i] for s, g in zip(signs, G)) for i in idx)
        )
        pars.append(tuple(a + (b - a) * Q(s + 1, 2) for s, (a, b) in zip(signs, box)))
    E = Error(
        e.center,
        e.columns,
        tuple((a - rem[i], b + rem[i]) for i, (a, b) in zip(idx, e.residual)),
    )
    return Image(tuple(points), tuple(pars), E)


def point_image(y):
    return Image(
        (tuple(y),), ((),), Error((Q(0),) * len(y), (), ((Q(0), Q(0)),) * len(y))
    )


def exact_witness(t, h, d, idx, eh, ed, ph, pd, zh, zd, y=None):
    a = m.response(t, h, tuple(ph))
    b = tuple(y) if d is None else tuple(m.response(t, d, tuple(pd))[i] for i in idx)
    ah = eh.offset(zh)
    ad = ed.offset(zd)
    reading = []
    for k, i in enumerate(idx):
        x = a[i] + ah[k]
        z = b[k] + ad[k]
        l, u = eh.residual[k]
        v, w = ed.residual[k]
        lo = max(x + l, z + v)
        hi = min(x + u, z + w)
        if lo > hi:
            return None
        reading.append(str(lo))
    return dict(
        kind="collision",
        ph=list(map(str, ph)),
        pd=list(map(str, pd)),
        zh=list(map(str, zh)),
        zd=list(map(str, zd)),
        reading=reading,
    )


def propose_witness(t, h, d, hb, db, idx, eh, ed, y, proposal):
    nh = len(hb)
    nd = len(db)
    kh = len(eh.columns)
    kd = len(ed.columns)

    def tryx(x):
        p = tuple(Q(float(v)).limit_denominator(10**8) for v in x)
        # Clamp rational proposals to the admitted domain.
        bounds = hb + db + ((Q(-1), Q(1)),) * (kh + kd)
        p = tuple(min(b, max(a, v)) for v, (a, b) in zip(p, bounds, strict=True))
        return exact_witness(
            t,
            h,
            d,
            idx,
            eh,
            ed,
            p[:nh],
            p[nh : nh + nd],
            p[nh + nd : nh + nd + kh],
            p[nh + nd + kh :],
            y,
        )

    center = mid(hb) + mid(db) + (Q(0),) * (kh + kd)
    r = tryx(center)
    if r:
        return r
    starts = [np.array(center, float)]
    if proposal and proposal["status"] == "COLLISION":
        x = [
            float(Q(v)) for k in ("healthy", "damaged", "zh", "zd") for v in proposal[k]
        ]
        r = tryx(x)
        if r:
            return r
        starts.append(np.array(x))
    bounds = np.array(hb + db + ((Q(-1), Q(1)),) * (kh + kd), float)
    c = np.array(eh.center, float) - np.array(ed.center, float)
    Bh = np.array(eh.columns, float).reshape(kh, len(idx))
    Bd = np.array(ed.columns, float).reshape(kd, len(idx))
    lo = np.array([float(v - u) for (_, u), (v, _) in zip(eh.residual, ed.residual)])
    hi = np.array([float(w - l) for (l, _), (_, w) in zip(eh.residual, ed.residual)])

    def fun(x):
        a = m.fast(t, h, x[:nh])[list(idx)]
        b = (
            np.array(y, float)
            if d is None
            else m.fast(t, d, x[nh : nh + nd])[list(idx)]
        )
        delta = a - b + c + x[nh + nd : nh + nd + kh] @ Bh - x[nh + nd + kh :] @ Bd
        # Aim slightly inside the feasible residual intervals.
        slack = (hi - lo) * 0.02
        return np.maximum(delta - (hi - slack), 0) + np.minimum(delta - (lo + slack), 0)

    if not len(idx):
        return tryx(center)
    for x in starts:
        try:
            s = least_squares(
                fun,
                np.clip(x, bounds[:, 0], bounds[:, 1]),
                bounds=(bounds[:, 0], bounds[:, 1]),
                max_nfev=35,
                ftol=1e-9,
                gtol=1e-9,
                xtol=1e-9,
            )
            r = tryx(s.x)
            if r:
                return r
        except (ValueError, np.linalg.LinAlgError):
            pass
    return None


def decide(t, h, d, idx, eh, ed=None, y=None, budget=BUDGET):
    idx = tuple(idx)
    if d is None:
        ed = point_image(y).error
    nodes = 0

    def walk(hb, db, depth):
        nonlocal nodes
        if nodes >= budget:
            return {"kind": "unknown"}
        nodes += 1
        H = image(t, h, hb, idx, eh)
        D = point_image(y) if d is None else image(t, d, db, idx, ed)
        r = solve(H, D) if H is not None and D is not None else None
        if r and r["status"] == "SEPARATED":
            return dict(kind="separated", w=r["w"], gap=r["gap"])
        # Search for original mechanical witnesses at the root and leaves.
        if depth == 0 or depth == DEPTH:
            w = propose_witness(t, h, d, hb, db, idx, eh, ed, y, r)
            if w:
                return w
        if depth >= DEPTH or nodes >= budget:
            return {"kind": "unknown"}
        choices = [
            ((b - a) * norm(A), side, i)
            for side, j, box in (("h", h, hb), ("d", d, db))
            if j is not None
            for i, ((a, b), A) in enumerate(zip(box, m.family(t, j)[1]))
        ]
        _, side, i = max(choices)
        box = hb if side == "h" else db
        a, b = box[i]
        c = (a + b) / 2
        children = []
        for sub in ((a, c), (c, b)):
            new = box[:i] + (sub,) + box[i + 1 :]
            ch = walk(new if side == "h" else hb, new if side == "d" else db, depth + 1)
            if ch["kind"] == "collision":
                return ch
            children.append(ch)
        return dict(kind="split", side=side, i=i, children=children)

    tree = walk(m.root(t, h), () if d is None else m.root(t, d), 0)

    def state(x):
        if x["kind"] != "split":
            return x["kind"].upper()
        return (
            "SEPARATED"
            if all(state(v) == "SEPARATED" for v in x["children"])
            else "UNKNOWN"
        )

    return dict(status=state(tree), nodes=nodes, tree=tree)
