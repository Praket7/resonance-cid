"""Independent exact stiffness assembly and receipt checker; no production imports."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
from pathlib import Path
import json


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def q(x):
    check(type(x) in (str, int, F), "not an exact rational")
    return F(x)


def vec(v, n):
    check(isinstance(v, (list, tuple)) and len(v) == n, "wrong vector size")
    return tuple(map(q, v))


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), F(0))


def limits(reg, site):
    if reg == "fixed":
        ab = ((F(0), F(0)),) * 2
    elif reg == "narrow":
        ab = ((F(1, 1200), F(1, 800)), (F(1, 60000000), F(1, 40000000)))
    elif reg in ("broad", "broad_noisy"):
        ab = ((F(1, 2000), F(1, 500)), (F(1, 100000000), F(1, 20000000)))
    else:
        raise ValueError("unsupported regime")
    return (
        *ab,
        (F(100, 103), F(100, 97)),
        (F(0), F(0)) if site < 0 else (F(1, 4), F(1, 3)),
    )


def physical(n, site, reg, p):
    check(
        type(n) is int and n in (2, 3, 4) and type(site) is int and -1 <= site < n,
        "bad model",
    )
    a, b, s, z = vec(p, 4)
    check(s > 0, "nonpositive stiffness scale")
    check(
        all(
            lo <= x <= hi
            for x, (lo, hi) in zip((a, b, s, z / s), limits(reg, site), strict=True)
        ),
        "point outside contract",
    )
    EI = tuple(
        F((20 + j % 2) * 10**9) / (s + (z if j == site else 0)) for j in range(n)
    )
    return a, b, EI


def assemble(EI, h=400, a=None, b=None):
    """Exact cubic Hermite bending energy in reference coordinate t in [0,1].
    Shape second derivatives with respect to t: (A+B*t).
    """
    check(
        type(h) is int and h > 0 and EI and all(v > 0 for v in EI), "invalid stiffness"
    )
    n = len(EI)
    N = 2 * (n + 1)
    K = [[F(0) for _ in range(N)] for _ in range(N)]
    herm = ((-6, 12), (-4 * h, 6 * h), (6, -12), (-2 * h, 6 * h))
    for i, ei in enumerate(EI):
        for j, (A, B) in enumerate(herm):
            for k, (C, D) in enumerate(herm):
                K[2 * i + j][2 * i + k] += (
                    ei / F(h**3) * (A * C + F(A * D + B * C, 2) + F(B * D, 3))
                )
    fixed = []
    for i, c in enumerate((a, b)):
        if c is not None:
            check(c >= 0, "negative compliance")
            if c == 0:
                fixed.append(i)
            else:
                K[i][i] += 1 / c
    return K, tuple(fixed)


def gauss(A, b):
    n = len(b)
    M = [list(row) + [val] for row, val in zip(A, b, strict=True)]
    for i in range(n):
        pivot = next((j for j in range(i, n) if M[j][i]), None)
        check(pivot is not None, "singular equilibrium")
        M[i], M[pivot] = M[pivot], M[i]
        d = M[i][i]
        M[i] = [v / d for v in M[i]]
        for j in range(n):
            if j != i and M[j][i]:
                d = M[j][i]
                M[j] = [x - d * y for x, y in zip(M[j], M[i], strict=True)]
    return tuple(row[-1] for row in M)


def stiffness_solution(EI, a, b, P, M, h=400):
    K, fixed = assemble(EI, h, a, b)
    N = len(K)
    f = [F(0)] * N
    f[-2:] = [F(P), F(M)]
    free = [i for i in range(N) if i not in fixed]
    # Exact positive LDL pivots on reduced stiffness (not numerical eigenvalues).
    A = [[K[i][j] for j in free] for i in free]
    T = [row[:] for row in A]
    for k in range(len(T)):
        check(T[k][k] > 0, "non-SPD reduced stiffness")
        for i in range(k + 1, len(T)):
            for j in range(k + 1, len(T)):
                T[i][j] -= T[i][k] * T[k][j] / T[k][k]
    sol = gauss(A, [f[i] for i in free])
    u = [F(0)] * N
    for i, v in zip(free, sol, strict=True):
        u[i] = v
    residual = tuple(dot(row, u) - fi for row, fi in zip(K, f, strict=True))
    check(all(residual[i] == 0 for i in free), "equilibrium residual")
    check(all(u[i] == 0 for i in fixed), "constraint violation")
    check(all(K[i][j] == K[j][i] for i in range(N) for j in range(N)), "asymmetry")
    # virtual work / equilibrium energy consistency for homogeneous fixed constraints.
    check(dot(u, [dot(row, u) for row in K]) == dot(u, f), "energy mismatch")
    return tuple(u), residual


@lru_cache(None)
def fe(n, site, reg, p):
    a, b, EI = physical(n, site, reg, p)
    out = []
    for P, M in ((100, 0), (0, 40000)):
        u, res = stiffness_solution(EI, a, b, P, M)
        L = 400 * n
        T = P * L + M
        # Independently verify spring force balance or reactions at eliminated coordinates.
        check(
            (u[0] / a == P and res[0] == 0) if a else (res[0] == -P),
            "root force balance",
        )
        check(
            (u[1] / b == T and res[1] == 0) if b else (res[1] == -T),
            "root moment balance",
        )
        out.extend(v * (400 if i % 2 else 1) for i, v in enumerate(u))
    return tuple(out)


@lru_cache(None)
def corners(n, site, reg):
    return tuple(
        dict.fromkeys((a, b, s, s * d) for a, b, s, d in product(*limits(reg, site)))
    )


@lru_cache(None)
def corner_fe(n, site, reg):
    return tuple(fe(n, site, reg, p) for p in corners(n, site, reg))


def expected_rows(n, design):
    block = 2 * (n + 1)
    return {
        "empty": (),
        "tip_F_w": (2 * n,),
        "tip_FM_w": (2 * n, block + 2 * n),
        "force_all_w": tuple(range(0, block, 2)),
        "force_all": tuple(range(block)),
        "full": tuple(range(2 * block)),
    }[design]


def err(n, reg, idx):
    block = 2 * (n + 1)
    e = ((-30, 50), (-40, 60)) if reg == "broad_noisy" else ((-2, 4), (-3, 5))
    return tuple(tuple(F(x, 1000) for x in e[i // block]) for i in idx)


def verify(r):
    n, j, reg, design = (r[k] for k in ("n", "site", "regime", "design"))
    check(
        type(n) is int and n in (2, 3, 4) and type(j) is int and 0 <= j < n, "bad case"
    )
    idx = expected_rows(n, design)
    check(
        tuple(r["rows"]) == idx and all(type(i) is int for i in r["rows"]),
        "row mismatch",
    )
    e = err(n, reg, idx)
    H = corner_fe(n, -1, reg)
    D = corner_fe(n, j, reg)
    status = r["status"]
    if status == "SEPARATED":
        w = vec(r["w"], len(idx))
        check(any(w), "zero direction")
        # Evaluate true FE endpoint linear projections with worst asymmetric error.
        low = min(sum((w[k] * v[i] for k, i in enumerate(idx)), F(0)) for v in H)
        high = max(sum((w[k] * v[i] for k, i in enumerate(idx)), F(0)) for v in D)
        for a, (lo, hi) in zip(w, e, strict=True):
            low += a * (lo if a >= 0 else hi)
            high += a * (hi if a >= 0 else lo)
        check(
            low - high > 0 and q(r["gap"]) == low - high,
            "false or corrupted separation",
        )
        check(r["method"] in ("marginal", "joint_direction"), "wrong method")
        if r["method"] == "marginal":
            check(sum(x != 0 for x in w) == 1, "not marginal")
    elif status == "COLLISION":
        h = vec(r["healthy"], 4)
        d = vec(r["damaged"], 4)
        hr = fe(n, -1, reg, h)
        dr = fe(n, j, reg, d)
        y = vec(r["reading"], len(idx))
        check(
            all(
                lo <= v - hr[i] <= hi and lo <= v - dr[i] <= hi
                for i, v, (lo, hi) in zip(idx, y, e, strict=True)
            ),
            "false collision",
        )
        check(r["method"] in ("center", "joint_point"), "wrong method")
        if r["method"] == "center":
            for site, p in [(-1, h), (j, d)]:
                v = corners(n, site, reg)
                check(
                    p == tuple(sum(x, F(0)) / len(v) for x in zip(*v, strict=True)),
                    "bad center",
                )
    elif status == "UNKNOWN":
        check(r["method"] == "unverified", "wrong unknown method")
    else:
        raise ValueError("invalid status")
    return status


def verify_all(records):
    names = ("empty", "tip_F_w", "tip_FM_w", "force_all_w", "force_all", "full")
    regimes = ("fixed", "narrow", "broad", "broad_noisy")
    expected = {
        (n, j, r, d)
        for n in (2, 3, 4)
        for j in range(n)
        for r in regimes
        for d in names
    }
    seen = {}
    for row in records:
        key = (row["n"], row["site"], row["regime"], row["design"])
        check(key in expected and key not in seen, "duplicate or unexpected receipt")
        seen[key] = verify(row)
    check(set(seen) == expected, "missing case")
    comparisons = 0

    def nested(inner, outer):
        nonlocal comparisons
        # For growing sets / shrinking observation: sep outer -> sep or unknown inner.
        check(
            not (seen[inner] == "COLLISION" and seen[outer] == "SEPARATED"),
            "contradictory nested decisions",
        )
        comparisons += 1

    for n in (2, 3, 4):
        for j in range(n):
            for d in names:
                for a, b in (
                    ("narrow", "broad"),
                    ("broad", "broad_noisy"),
                    ("narrow", "broad_noisy"),
                ):
                    nested((n, j, a, d), (n, j, b, d))
            for r in regimes:
                for a, b in product(names, repeat=2):
                    if set(expected_rows(n, a)) > set(expected_rows(n, b)):
                        nested((n, j, r, a), (n, j, r, b))
    return {
        "counts": dict(Counter(seen.values())),
        "nested_comparisons": comparisons,
        "fe_cache": fe.cache_info()._asdict(),
        "vertex_sets": corner_fe.cache_info().currsize,
    }


if __name__ == "__main__":
    p = Path(__file__).resolve().parent
    d = json.loads((p / "receipts.json").read_text())
    out = verify_all(d["records"])
    check(out["counts"] == d["counts"], "summary count mismatch")
    (p / "independent_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
