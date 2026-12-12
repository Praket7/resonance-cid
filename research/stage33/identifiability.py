"""Exact certificates for rational affine observation sets.

Floating LP only proposes witnesses; exact arithmetic verifies all conclusions.
"""

import hashlib
import json
from dataclasses import dataclass
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rat(x):
    require(type(x) in (str, int, Q), "exact rational input required")
    return Q(x)


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def absvec(a):
    return tuple(abs(x) for x in a)


def strings(a):
    return [str(x) for x in a]


def digest(obj):
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


@dataclass(frozen=True)
class BoxImage:
    """Exact affine image of independent closed [-1,1] intervals."""

    center: tuple
    generators: tuple = ()

    def __post_init__(self):
        c = tuple(rat(x) for x in self.center)
        g = tuple(tuple(rat(x) for x in v) for v in self.generators)
        require(bool(c) and all(len(v) == len(c) for v in g), "invalid box image")
        object.__setattr__(self, "center", c)
        object.__setattr__(self, "generators", g)

    def point(self, z):
        z = tuple(rat(x) for x in z)
        require(
            len(z) == len(self.generators) and all(abs(x) <= 1 for x in z),
            "outside parameter box",
        )
        return tuple(
            v + sum((t * g[i] for t, g in zip(z, self.generators, strict=True)), Q(0))
            for i, v in enumerate(self.center)
        )

    def project(self, rows):
        rows = tuple(tuple(rat(x) for x in row) for row in rows)
        require(
            rows and all(len(r) == len(self.center) for r in rows),
            "invalid measurement map",
        )
        return BoxImage(
            tuple(dot(r, self.center) for r in rows),
            tuple(tuple(dot(r, g) for r in rows) for g in self.generators),
        )

    def select(self, indices):
        indices = tuple(indices)
        require(
            indices
            and len(set(indices)) == len(indices)
            and all(type(i) is int and 0 <= i < len(self.center) for i in indices),
            "invalid measurement subset",
        )
        return BoxImage(
            tuple(self.center[i] for i in indices),
            tuple(tuple(g[i] for i in indices) for g in self.generators),
        )

    def data(self):
        return {
            "center": strings(self.center),
            "generators": [strings(v) for v in self.generators],
        }


@dataclass(frozen=True)
class Problem:
    healthy: BoxImage
    modified: BoxImage
    healthy_error: tuple
    modified_error: tuple
    scale: tuple

    def __post_init__(self):
        n = len(self.healthy.center)
        require(len(self.modified.center) == n, "observation dimension mismatch")
        for field in ("healthy_error", "modified_error", "scale"):
            v = tuple(rat(x) for x in getattr(self, field))
            require(
                len(v) == n and all(x >= 0 for x in v), "invalid error or scale vector"
            )
            if field == "scale":
                require(all(x > 0 for x in v), "strictly positive scale required")
            object.__setattr__(self, field, v)

    @property
    def columns(self):
        return self.healthy.generators + tuple(
            tuple(-x for x in g) for g in self.modified.generators
        )

    @property
    def b(self):
        return sub(self.modified.center, self.healthy.center)

    @property
    def error(self):
        return add(self.healthy_error, self.modified_error)

    def select(self, idx):
        idx = tuple(idx)
        return Problem(
            self.healthy.select(idx),
            self.modified.select(idx),
            tuple(self.healthy_error[i] for i in idx),
            tuple(self.modified_error[i] for i in idx),
            tuple(self.scale[i] for i in idx),
        )

    def data(self):
        return {
            "healthy": self.healthy.data(),
            "modified": self.modified.data(),
            "healthy_error": strings(self.healthy_error),
            "modified_error": strings(self.modified_error),
            "scale": strings(self.scale),
        }


def residual(p, z):
    n = len(p.healthy.generators)
    return sub(p.modified.point(z[n:]), p.healthy.point(z[:n]))


def upper(p, z):
    return max(
        Q(0),
        *(
            (abs(r) - e) / s
            for r, e, s in zip(residual(p, z), p.error, p.scale, strict=True)
        ),
    )


def lower(p, w):
    require(len(w) == len(p.b) and dot(absvec(w), p.scale) <= 1, "dual norm exceeded")
    return (
        dot(w, p.b)
        - sum((abs(dot(w, g)) for g in p.columns), Q(0))
        - dot(absvec(w), p.error)
    )


def direction(p, w):
    w = tuple(w)
    norm = dot(absvec(w), p.scale)
    return tuple(x / norm for x in w) if norm else w


def vertex(rows, rhs, x):
    """Recover an exact vertex from near-active inequalities; never trust floating feasibility."""
    n = len(x)
    if not n:
        return ()
    # Rank selection uses exact elimination; the floating slack only sorts candidates.
    order = sorted(
        range(len(rows)),
        key=lambda i: (
            abs(
                float(rhs[i])
                - sum(float(a) * b for a, b in zip(rows[i], x, strict=True))
            )
            / (1 + abs(float(rhs[i])) + sum(abs(float(a)) for a in rows[i]))
        ),
    )
    basis = {}
    for idx in order:
        row = list(rows[idx]) + [rhs[idx]]
        for pivot, v in sorted(basis.items()):
            a = row[pivot]
            if a:
                row = [z - a * y for z, y in zip(row, v, strict=True)]
        pivot = next((i for i in range(n) if row[i]), None)
        if pivot is None:
            continue
        a = row[pivot]
        row = [v / a for v in row]
        # Clear new pivot in all previous rows, maintaining RREF.
        for i, v in list(basis.items()):
            if v[pivot]:
                basis[i] = [z - v[pivot] * y for z, y in zip(v, row, strict=True)]
        basis[pivot] = row
        if len(basis) == n:
            out = tuple(basis[i][-1] for i in range(n))
            if all(dot(r, out) <= b for r, b in zip(rows, rhs, strict=True)):
                return out
            return None
    return None


def lp_arrays(p):
    cols = p.columns
    n = len(cols)
    rows = []
    rhs = []
    for i, (b, e, s) in enumerate(zip(p.b, p.error, p.scale, strict=True)):
        v = tuple(g[i] for g in cols)
        rows.extend((v + (-s,), tuple(-x for x in v) + (-s,)))
        rhs.extend((b + e, -b + e))
    for j in range(n):
        v = tuple(Q(i == j) for i in range(n + 1))
        rows.extend((v, tuple(-x for x in v)))
        rhs.extend((Q(1), Q(1)))
    rows.append((Q(0),) * n + (Q(-1),))
    rhs.append(Q(0))
    return rows, rhs


def collision(p, z):
    """Construct exact common observation and the two bounded errors."""
    n = len(p.healthy.generators)
    h = p.healthy.point(z[:n])
    d = p.modified.point(z[n:])
    r = sub(d, h)
    require(
        all(abs(v) <= e for v, e in zip(r, p.error, strict=True)), "not a collision"
    )
    eh = tuple(
        v * a / e if e else Q(0)
        for v, a, e in zip(r, p.healthy_error, p.error, strict=True)
    )
    ed = tuple(
        -v * a / e if e else Q(0)
        for v, a, e in zip(r, p.modified_error, p.error, strict=True)
    )
    y = add(h, eh)
    require(y == add(d, ed), "collision construction error")
    return {
        "healthy_parameters": strings(z[:n]),
        "modified_parameters": strings(z[n:]),
        "healthy_error": strings(eh),
        "modified_error": strings(ed),
        "observation": strings(y),
    }


def receipt(p, z, w):
    """Build an exact checked bracket from any feasible primal and direction."""
    z, w = tuple(z), tuple(w)
    u, lo = upper(p, z), lower(p, w)
    if lo < 0:
        w = (Q(0),) * len(p.b)
        lo = Q(0)
    require(0 <= lo <= u, "inconsistent exact bracket")
    status = "COLLISION" if u == 0 else "SEPARATED" if lo > 0 else "UNRESOLVED"
    result = {
        "problem_sha256": digest(p.data()),
        "status": status,
        "lower": str(lo),
        "upper": str(u),
        "primal": strings(z),
        "dual": strings(w),
        "collision": collision(p, z) if status == "COLLISION" else None,
    }
    require(verify(p, result), "certificate self-check failed")
    return result


def oracle(obj, rows, rhs):
    try:
        a, b = np.asarray(rows, float), np.asarray(rhs, float)
        cost = np.asarray(obj, float)
        if not (
            np.isfinite(a).all() and np.isfinite(b).all() and np.isfinite(cost).all()
        ):
            return None
        sol = linprog(
            cost, A_ub=a, b_ub=b, bounds=[(None, None)] * len(cost), method="highs"
        )
        if sol.success and np.isfinite(sol.x).all():
            return sol
    except (ValueError, OverflowError, FloatingPointError):
        pass
    return None


def propose(p):
    """Return a checked primal/dual distance bracket and, if possible, a decision."""
    n, m = len(p.columns), len(p.b)
    rows, rhs = lp_arrays(p)
    z_best = (Q(0),) * n
    u_best = upper(p, z_best)
    w_best = (Q(0),) * m
    l_best = Q(0)
    if not u_best:
        return receipt(p, z_best, w_best)
    # Coordinate-only directions are exact and work even when an oracle fails.
    for i in range(m):
        for sign in (-1, 1):
            w = tuple(Q(sign) / p.scale[i] if j == i else Q(0) for j in range(m))
            lo = lower(p, w)
            if lo > l_best:
                w_best, l_best = w, lo
    if l_best == u_best:
        return receipt(p, z_best, w_best)
    sol = oracle([0] * n + [1], rows, rhs)
    if sol is not None:
        for denominator in (1000, 1000000, 1000000000):
            z = tuple(
                max(Q(-1), min(Q(1), Q(float(x)).limit_denominator(denominator)))
                for x in sol.x[:n]
            )
            u = upper(p, z)
            if u < u_best:
                z_best, u_best = z, u
            if u_best == 0:
                return receipt(p, z_best, (Q(0),) * m)
        ys = sol.ineqlin.marginals[: 2 * m]
        floats = [float(ys[2 * i] - ys[2 * i + 1]) for i in range(m)]
        if all(np.isfinite(x) for x in floats):
            for denominator in (1000, 1000000, 1000000000):
                w = direction(
                    p, tuple(Q(x).limit_denominator(denominator) for x in floats)
                )
                lo = lower(p, w)
                if lo > l_best:
                    w_best, l_best = w, lo
                if l_best == u_best:
                    return receipt(p, z_best, w_best)
        # Only recover an exact vertex if rational proposals did not close the gap.
        v = vertex(rows, rhs, sol.x)
        if v is not None:
            z = v[:n]
            u = upper(p, z)
            if u < u_best:
                z_best, u_best = z, u
        if l_best < u_best and u_best > 0:
            w = dual_vertex(p)
            if w is not None and lower(p, w) > l_best:
                w_best, l_best = w, lower(p, w)
    return receipt(p, z_best, w_best)


def retarget_error(original, certificate, new):
    """Reuse checked parameters/direction after changing only the observation errors."""
    require(verify(original, certificate), "invalid source receipt")
    require(
        original.healthy == new.healthy
        and original.modified == new.modified
        and original.scale == new.scale,
        "only error changes allowed",
    )
    return receipt(
        new,
        tuple(rat(x) for x in certificate["primal"]),
        tuple(rat(x) for x in certificate["dual"]),
    )


def dual_vertex(p):
    m, n = len(p.b), len(p.columns)
    k = 2 * m + n
    rows = []
    rhs = []
    for i in range(k):
        rows.append(tuple(Q(-int(i == j)) for j in range(k)))
        rhs.append(Q(0))
    rows.append(p.scale + p.scale + (Q(0),) * n)
    rhs.append(Q(1))
    for j, g in enumerate(p.columns):
        for sign in (-1, 1):
            rows.append(
                tuple(sign * x for x in g)
                + tuple(-sign * x for x in g)
                + tuple(Q(-int(j == i)) for i in range(n))
            )
            rhs.append(Q(0))
    obj = (
        tuple(e - b for e, b in zip(p.error, p.b, strict=True))
        + tuple(e + b for e, b in zip(p.error, p.b, strict=True))
        + (Q(1),) * n
    )
    sol = oracle(obj, rows, rhs)
    if sol is None:
        return None
    v = vertex(rows, rhs, sol.x)
    if v is None:
        return None
    return direction(p, sub(v[:m], v[m : 2 * m]))


def verify(p, r):
    """Independent certificate acceptance: no optimizer or floating point."""
    try:
        require(
            set(r)
            == {
                "problem_sha256",
                "status",
                "lower",
                "upper",
                "primal",
                "dual",
                "collision",
            },
            "certificate schema",
        )
        require(r["problem_sha256"] == digest(p.data()), "problem digest mismatch")
        require(
            type(r["primal"]) is list and type(r["dual"]) is list, "proof vector schema"
        )
        require(
            all(
                type(x) is str and str(rat(x)) == x
                for x in [*r["primal"], *r["dual"], r["upper"], r["lower"]]
            ),
            "noncanonical rational receipt",
        )
        z = tuple(rat(x) for x in r["primal"])
        w = tuple(rat(x) for x in r["dual"])
        u = upper(p, z)
        lo = lower(p, w)
        require(
            rat(r["upper"]) == u and rat(r["lower"]) == lo and 0 <= lo <= u,
            "invalid bound",
        )
        status = "COLLISION" if u == 0 else "SEPARATED" if lo > 0 else "UNRESOLVED"
        require(r["status"] == status, "wrong status")
        require(
            r["collision"] == (collision(p, z) if status == "COLLISION" else None),
            "invalid common observation",
        )
        return True
    except (ValueError, TypeError, KeyError, ZeroDivisionError, IndexError):
        return False


def union_status(records):
    """Existential collision, universal separation; never treat UNKNOWN as success."""
    require(bool(records), "nonempty pair bank required")
    states = [r["status"] for r in records]
    require(
        all(s in ("COLLISION", "SEPARATED", "UNRESOLVED") for s in states), "bad status"
    )
    return (
        "COLLISION"
        if "COLLISION" in states
        else "SEPARATED"
        if all(s == "SEPARATED" for s in states)
        else "UNRESOLVED"
    )


def restrict_collision(full, cert, indices):
    require(
        verify(full, cert) and cert["status"] == "COLLISION",
        "verified collision required",
    )
    subproblem = full.select(tuple(indices))
    r = receipt(
        subproblem, tuple(map(rat, cert["primal"])), (Q(0),) * len(subproblem.b)
    )
    require(r["status"] == "COLLISION", "collision projection failed")
    return r


def lift_separator(full, indices, cert):
    indices = tuple(indices)
    small = full.select(indices)
    require(
        verify(small, cert) and cert["status"] == "SEPARATED",
        "verified separator required",
    )
    w = [Q(0)] * len(full.b)
    for i, v in zip(indices, cert["dual"], strict=True):
        w[i] = rat(v)
    r = receipt(full, tuple(map(rat, cert["primal"])), tuple(w))
    require(
        r["status"] == "SEPARATED" and r["lower"] == cert["lower"],
        "separator lifting failed",
    )
    return r
