from fractions import Fraction as Q
from functools import lru_cache
from research.stage44b2 import model as m
from research.stage44b3.joint import Error, Image, solve, indices, rat, common

PROFILES = ("independent", "common", "opposing", "calibration", "perfect")


@lru_cache(None)
def error(n, profile):
    m.valid(n, -1, "broad")
    if profile not in PROFILES:
        raise ValueError("unsupported profile")
    rows = m.rows(n)
    a = tuple(Q(40 + 10 * l, 1000) for l, _, _ in rows)
    if profile == "independent":
        return Error((Q(1, 100),) * len(a), (), tuple((-x, x) for x in a))
    if profile == "perfect":
        return Error(
            (Q(1, 100),) * len(a),
            tuple(
                tuple(
                    x if l == j else Q(0) for x, (l, _, _) in zip(a, rows, strict=True)
                )
                for j in (0, 1)
            ),
            ((Q(0), Q(0)),) * len(a),
        )
    c = []
    for j in (0, 1):
        c.append(
            tuple(
                (x - Q(1, 100)) * (1 if profile != "opposing" or k == "w" else -1)
                if (l == j if profile != "calibration" else k == ("w", "theta")[j])
                else Q(0)
                for x, (l, _, k) in zip(a, rows, strict=True)
            )
        )
    return Error(
        (Q(1, 200),) * len(a), tuple(c), ((Q(-5, 1000), Q(15, 1000)),) * len(a)
    )


@lru_cache(None)
def image(n, site, profile):
    return Image(
        m.vertex_responses(n, site, "broad"),
        m.vertices(n, site, "broad"),
        error(n, profile),
    )


def query(n, site, profile, idx):
    m.valid(n, site, "broad")
    m.need(site >= 0, "damage site required")
    idx = indices(idx, len(m.rows(n)))
    return dict(
        n=n,
        site=site,
        profile=profile,
        rows=list(idx),
        **solve(
            image(n, -1, profile).project(idx), image(n, site, profile).project(idx)
        ),
    )


def groups(n):
    return tuple((i, i + 1) for i in range(0, len(m.rows(n)), 2))


def group_rows(n, mask):
    g = groups(n)
    m.need(type(mask) is int and 0 <= mask < 1 << len(g), "bad group mask")
    return tuple(i for j, rs in enumerate(g) if mask >> j & 1 for i in rs)


def cost(n, mask, objective):
    m.need(objective in ("count", "workload"), "bad objective")
    group_rows(n, mask)
    return sum(
        1 if objective == "count" else 2 + (j >= n + 1)
        for j in range(len(groups(n)))
        if mask >> j & 1
    )


def cut(r):
    m.need(r["status"] == "COLLISION", "no actual witness")
    n, j, p = r["n"], r["site"], r["profile"]
    e = error(n, p)
    a = m.response(n, -1, "broad", r["healthy"])
    b = m.response(n, j, "broad", r["damaged"])
    h = tuple(x + y for x, y in zip(a, e.offset(r["zh"]), strict=True))
    d = tuple(x + y for x, y in zip(b, e.offset(r["zd"]), strict=True))
    diff = {
        i
        for i, (x, y, (lo, hi)) in enumerate(zip(h, d, e.residual, strict=True))
        if abs(x - y) > hi - lo
    }
    m.need(not diff.intersection(r["rows"]), "invalid collision cut")
    return sum(1 << k for k, rs in enumerate(groups(n)) if diff.intersection(rs))
