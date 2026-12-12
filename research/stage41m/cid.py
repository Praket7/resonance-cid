"""Exact rational shared-condition affine discrimination, conditional on declared bounds."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path


def vec(x):
    return tuple(F(v) for v in x)


def intersect(a, b, r, y, domain):
    """Solve |y_i-a_i-b_i*t| <= r_i, t in domain. All arithmetic exact."""
    a, b, r, y = map(vec, (a, b, r, y))
    lo, hi = vec(domain)
    if not len(a) == len(b) == len(r) == len(y) or lo > hi or any(v < 0 for v in r):
        raise ValueError("invalid contract")
    lower, upper = "domain lower", "domain upper"
    for i, (ai, bi, ri, yi) in enumerate(zip(a, b, r, y)):
        delta = yi - ai
        if not bi:
            if abs(delta) > ri:
                return {"status": "EXCLUDED", "constant_row": i, "gap": abs(delta) - ri}
            continue
        l, h = sorted(((delta - ri) / bi, (delta + ri) / bi))
        if l > lo:
            lo, lower = l, i
        if h < hi:
            hi, upper = h, i
        if lo > hi:
            return {
                "status": "EXCLUDED",
                "lower": lo,
                "upper": hi,
                "lower_row": lower,
                "upper_row": upper,
            }
    t = (lo + hi) / 2
    e = tuple(yi - ai - bi * t for ai, bi, yi in zip(a, b, y))
    assert all(abs(ei) <= ri for ei, ri in zip(e, r))
    return {"status": "COMPATIBLE", "t": t, "error": e, "interval": (lo, hi)}


def pair(a, d, b, rh, rd, th, td):
    """Both classes share slope b; independent latent conditions and box errors."""
    a, d, b, rh, rd = map(vec, (a, d, b, rh, rd))
    th, td = vec(th), vec(td)
    if (
        not len(a) == len(d) == len(b) == len(rh) == len(rd)
        or th[0] > th[1]
        or td[0] > td[1]
        or min((*rh, *rd), default=0) < 0
    ):
        raise ValueError("invalid contract")
    out = intersect(
        a, b, [x + y for x, y in zip(rh, rd)], d, (th[0] - td[1], th[1] - td[0])
    )
    if out["status"] == "EXCLUDED":
        return {**out, "status": "SEPARATED"}
    dt = out["t"]
    t_h = max(th[0], td[0] + dt)
    t_d = t_h - dt
    assert th[0] <= t_h <= th[1] and td[0] <= t_d <= td[1]
    h = tuple(x + s * t_h for x, s in zip(a, b))
    m = tuple(x + s * t_d for x, s in zip(d, b))
    y = tuple(max(x - e, z - f) for x, z, e, f in zip(h, m, rh, rd))
    assert all(
        abs(v - x) <= e and abs(v - z) <= f for v, x, z, e, f in zip(y, h, m, rh, rd)
    )
    return {
        "status": "COLLISION",
        "t_h": t_h,
        "t_d": t_d,
        "y": y,
        "error_h": tuple(v - x for v, x in zip(y, h)),
        "error_d": tuple(v - z for v, z in zip(y, m)),
    }


def rounded_radius(a, b, qa, qb, domain, measurement, model):
    a, b, qa, qb, measurement, model = map(vec, (a, b, qa, qb, measurement, model))
    if (
        len({len(v) for v in (a, b, qa, qb, measurement, model)}) != 1
        or min((*measurement, *model), default=0) < 0
    ):
        raise ValueError("invalid error budget")
    lo, hi = vec(domain)
    if lo > hi:
        raise ValueError("invalid condition domain")
    t = max(abs(lo), abs(hi))
    rounding = tuple(abs(x - u) + t * abs(y - v) for x, y, u, v in zip(a, b, qa, qb))
    return {
        "rounding": rounding,
        "measurement": measurement,
        "model": model,
        "total": tuple(x + y + z for x, y, z in zip(rounding, measurement, model)),
    }


def rank(rows):
    a = [list(vec(row)) for row in rows]
    if not a:
        return 0
    k = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        q = a[k][j]
        a[k] = [v / q for v in a[k]]
        for i in range(k + 1, len(a)):
            q = a[i][j]
            a[i] = [v - q * w for v, w in zip(a[i], a[k])]
        k += 1
        if k == len(a):
            break
    return k


def experiment():
    # Synthetic affine response coordinates, not actual sensors or identified modes.
    b = vec([1, 1, 1, 1, 0])
    a = vec([0] * 5)
    damage = [
        vec(v)
        for v in [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 0, 1, 0, 0], [0, 0, 0, 1, 0]]
    ]
    r = vec(["1/10"] * 5)
    cost = [2, 1, 3, 2, 4]
    domain = (-1, 1)
    catalog = []
    for n in range(6):
        for s in combinations(range(5), n):
            sub = lambda v: [v[i] for i in s]
            nuisance = [[b[i]] for i in s]
            full = [[b[i], *[v[i] for v in damage]] for i in s]
            receipts = [
                pair(sub(a), sub(v), sub(b), sub(r), sub(r), domain, domain)
                for v in damage
            ]
            catalog.append(
                {
                    "rows": s,
                    "cost": sum(cost[i] for i in s),
                    "projected_rank": rank(full) - rank(nuisance),
                    "all_separated": all(v["status"] == "SEPARATED" for v in receipts),
                    "receipts": receipts,
                }
            )
    uniform = pair(a, [1, 1, 1, 1, 0], b, r, r, domain, domain)
    # Fifth reading directly measures uniform loss independently of temperature.
    augmented = pair(a, [1, 1, 1, 1, 1], b, r, r, domain, domain)
    return {
        "scope": "synthetic rational affine catalog, not a physical identification claim",
        "costs": cost,
        "catalog": catalog,
        "optimum": min(
            (x for x in catalog if x["all_separated"]), key=lambda x: x["cost"]
        ),
        "uniform_collision": uniform,
        "independent_reading": augmented,
    }


if __name__ == "__main__":
    p = Path(__file__).with_name("mechanics.json")
    p.write_text(json.dumps(experiment(), default=str, indent=2, sort_keys=True) + "\n")
