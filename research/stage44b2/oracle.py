"""LP proposals, exact rational receipts; never trust solver status alone."""

from fractions import Fraction as Q
from itertools import product
import numpy as np
from scipy.optimize import linprog
from research.stage44b2 import model as m


def st(v):
    return [str(x) for x in v]


def midpoint(vs):
    return tuple(sum(x, Q(0)) / len(vs) for x in zip(*vs, strict=True))


def mix(weights, vs):
    q = [Q(float(max(0, x))).limit_denominator(10**9) for x in weights]
    total = sum(q)
    if total <= 0:
        return None
    return tuple(
        sum((a * b for a, b in zip(q, coords, strict=True)), Q(0)) / total
        for coords in zip(*vs, strict=True)
    )


def solve(n, site, reg, name):
    m.valid(n, site, reg)
    m.need(site >= 0, "damage site required")
    idx = m.subset(n, name)
    e = m.errors(n, reg, idx)
    hv = m.vertices(n, -1, reg)
    dv = m.vertices(n, site, reg)
    H = [m.project(v, idx) for v in m.vertex_responses(n, -1, reg)]
    D = [m.project(v, idx) for v in m.vertex_responses(n, site, reg)]
    k = len(idx)
    base = dict(n=n, site=site, regime=reg, design=name, rows=list(idx))

    def sep(w, method):
        lo, hi = m.directional_bounds(H, e, w)
        dl, dh = m.directional_bounds(D, e, w)
        if lo > dh:
            return {
                **base,
                "status": "SEPARATED",
                "method": method,
                "w": st(w),
                "gap": str(lo - dh),
            }

    def coll(h, d, method):
        if h is None or d is None:
            return None
        hr = m.project(m.response(n, -1, reg, h), idx)
        dr = m.project(m.response(n, site, reg, d), idx)
        y = m.common_reading(hr, dr, e)
        if y is not None:
            return {
                **base,
                "status": "COLLISION",
                "method": method,
                "healthy": st(h),
                "damaged": st(d),
                "reading": st(y),
            }

    for j, sgn in product(range(k), (1, -1)):
        w = tuple(Q(sgn if i == j else 0) for i in range(k))
        r = sep(w, "marginal")
        if r:
            return r
    r = coll(midpoint(hv), midpoint(dv), "center")
    if r:
        return r
    # Direction LP: w = w+ - w-, alpha<=wH, beta>=wD.
    hf = np.array(H, dtype=float)
    df = np.array(D, dtype=float)
    width = np.array([float(b - a) for a, b in e])
    A = np.vstack(
        (
            np.c_[-hf, hf, np.ones(len(H)), np.zeros(len(H))],
            np.c_[df, -df, np.zeros(len(D)), -np.ones(len(D))],
            np.r_[np.ones(2 * k), 0, 0][None, :],
        )
    )
    p = linprog(
        np.r_[width, width, -1, 1],
        A_ub=A,
        b_ub=np.r_[np.zeros(len(H) + len(D)), 1],
        bounds=[(0, None)] * (2 * k) + [(None, None)] * 2,
        method="highs",
    )
    if p.success:
        w = tuple(
            Q(float(x)).limit_denominator(10**8) for x in p.x[:k] - p.x[k : 2 * k]
        )
        r = sep(w, "joint_direction")
        if r:
            return r
    # Collision LP: maximize common slack in every difference bound.
    nh, nd = len(H), len(D)
    diff = np.c_[hf.T, -df.T]
    A = np.vstack((np.c_[diff, np.ones(k)], np.c_[-diff, np.ones(k)]))
    Aeq = np.array(
        [np.r_[np.ones(nh), np.zeros(nd + 1)], np.r_[np.zeros(nh), np.ones(nd), 0]]
    )
    p = linprog(
        np.r_[np.zeros(nh + nd), -1],
        A_ub=A,
        b_ub=np.r_[width, width],
        A_eq=Aeq,
        b_eq=[1, 1],
        bounds=[(0, 1)] * (nh + nd) + [(None, None)],
        method="highs",
    )
    if p.success:
        r = coll(mix(p.x[:nh], hv), mix(p.x[nh : nh + nd], dv), "joint_point")
        if r:
            return r
    return {**base, "status": "UNKNOWN", "method": "unverified"}
