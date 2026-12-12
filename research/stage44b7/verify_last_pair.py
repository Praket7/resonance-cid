"""Independent tensor interpolation identity and positivity audit for final B6 query."""

from fractions import Fraction as Q
from itertools import product
from math import lcm, comb
from pathlib import Path
import gzip, json
from research.stage44b7 import independent as v

P = Path(__file__).resolve().parent


def rank(A):
    A = [list(map(Q, r)) for r in A]
    n = len(A)
    m = len(A[0])
    r = 0
    for j in range(m):
        k = next((i for i in range(r, n) if A[i][j]), None)
        if k is None:
            continue
        A[r], A[k] = A[k], A[r]
        pivot = A[r][j]
        for i in range(r + 1, n):
            a = A[i][j] / pivot
            if a:
                A[i] = [x - a * y for x, y in zip(A[i], A[r])]
        r += 1
        if r == n:
            break
    return r


def det(A):
    A = [list(map(Q, r)) for r in A]
    ans = Q(1)
    n = len(A)
    for j in range(n):
        k = next((i for i in range(j, n) if A[i][j]), None)
        if k is None:
            return Q(0)
        if k != j:
            A[j], A[k] = A[k], A[j]
            ans = -ans
        p = A[j][j]
        ans *= p
        for i in range(j + 1, n):
            a = A[i][j] / p
            if a:
                for k in range(j + 1, n):
                    A[i][k] -= a * A[j][k]
                A[i][j] = Q(0)
    return ans


def main():
    with gzip.open(P / "exploratory_polynomial.json.gz", "rt") as f:
        d = json.load(f)
    w = tuple(map(Q, d["w"]))
    h = Q(d["healthy_lower"])
    g = Q(d["damage_upper"])
    assert len(w) == 4 and sum(w) == 0 and any(w)
    e = v.error("truss", "common", Q(1), (0, 1, 2, 3))
    lo, hi = v.v.support(e, w)
    gap = h - g + lo - hi
    assert gap == Q(d["gap"]) > 0
    count = 0
    coeff = 0
    bounds = []
    for c in d["cases"]:
        j = c["site"]
        n = 3 if j == -1 else 4
        z = (Q(-1),) * n
        K = v.K("truss", j, z)
        T = []
        for i in range(n):
            x = list(z)
            x[i] = Q(1)
            B = v.K("truss", j, tuple(x))
            T.append(tuple(tuple(a - b for a, b in zip(r, s)) for r, s in zip(B, K)))
        degree = tuple(rank(A) for A in T)
        assert degree == tuple(c["degree"]), (degree, c["degree"])
        f = v.elements("truss")[5][0]
        thr = h if j == -1 else g
        # Reconstruct row scalings independently, using exact affine endpoint differences.
        scales = [
            lcm(
                *(
                    Q(x).denominator
                    for x in tuple(K[i]) + tuple(a for B in T for a in B[i]) + (f[i],)
                )
            )
            for i in range(len(K))
        ]
        scales.append(
            lcm(*(Q(x).denominator for x in tuple(-1000 * a for a in w) + (thr,)))
        )
        scale = Q(1)
        for a in scales:
            scale *= a
        poly = {tuple(k): Q(x) for k, x in c["polynomial"]}
        assert len(poly) == len(c["polynomial"]) and all(
            len(k) == n
            and all(type(a) is int and 0 <= a <= b for a, b in zip(k, degree))
            for k in poly
        )
        # Rank of each coefficient matrix bounds the partial determinant degree.
        # Equality at all tensor grid points therefore proves polynomial identity.
        for x in product(
            *(tuple(Q(i, a) for i in range(a + 1)) if a else (Q(0),) for a in degree)
        ):
            A = v.K("truss", j, tuple(2 * a - 1 for a in x))
            M = [list(r) + [f[i]] for i, r in enumerate(A)]
            M.append([-1000 * w[i] if i < 4 else Q(0) for i in range(len(A))] + [-thr])
            expected = det(M) * scale * (1 if j == -1 else -1)
            actual = sum(a * product_power(x, k) for k, a in poly.items())
            assert actual == expected, (j, x)
            count += 1
        # Independently recover Bernstein coefficients from power-basis identity.
        minimum = None
        for i in product(*(range(a + 1) for a in degree)):
            b = Q(0)
            for k, a in poly.items():
                if any(x > y for x, y in zip(k, i)):
                    continue
                for x, y, z in zip(k, i, degree):
                    a *= Q(comb(y, x), comb(z, x))
                b += a
            assert b > 0
            minimum = b if minimum is None else min(minimum, b)
            coeff += 1
        assert (
            c["tree"] == {"kind": "positive", "minimum": str(minimum)}
            and c["positive"]
            and c["nodes"] == 1
        )
        bounds.append(
            dict(site=j, partial_degrees=list(degree), minimum_bernstein=str(minimum))
        )
    assert {c["site"] for c in d["cases"]} == {-1, 3} and d["status"] == "SEPARATED"
    out = dict(
        status="SEPARATED",
        gap_mm=str(gap),
        exact_determinant_identity_points=count,
        positive_bernstein_coefficients=coeff,
        cases=bounds,
    )
    (P / "exploratory_polynomial_verification.json").write_text(
        json.dumps(out, indent=2) + "\n"
    )
    print(out)


def product_power(x, k):
    z = Q(1)
    for a, b in zip(x, k):
        z *= a**b
    return z


if __name__ == "__main__":
    main()
