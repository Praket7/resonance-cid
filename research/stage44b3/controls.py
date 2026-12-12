"""Hand-solvable joint error examples, exhaustive small projection and cut controls."""

from fractions import Fraction as Q
from itertools import product
from random import Random
from pathlib import Path
import json
from research.stage44b3.joint import Error, Image, solve, dot
from research.stage44b3 import beam as b, independent as ind
from research.stage44b2 import model as m, independent as fe


def single(p, e):
    return Image((tuple(p),), ((),), e)


def run():
    zero = lambda k: ((Q(0), Q(0)),) * k
    e = Error((0, 0, 0), ((1, 1, 1),), zero(3))
    H = single((0, 0, 0), e)
    D = single((0, 1, 2), e)
    cuts = []
    decisions = {}
    for mask in range(8):
        idx = tuple(i for i in range(3) if mask >> i & 1)
        r = solve(H.project(idx), D.project(idx))
        # Exact continuous feasibility: zH-zD equals all selected offsets.
        offsets = {D.points[0][i] for i in idx}
        feasible = not offsets or len(offsets) == 1 and abs(next(iter(offsets))) <= 2
        assert (r["status"] == "COLLISION") == feasible and r["status"] != "UNKNOWN"
        if feasible:
            delta = Q(r["zh"][0]) - Q(r["zd"][0])
            assert all(delta == D.points[0][i] for i in idx)
            cut = sum(1 << i for i in range(3) if delta != D.points[0][i])
            assert mask & cut == 0
            cuts.append(cut)
        else:
            w = tuple(map(Q, r["w"]))
            assert (
                H.project(idx).bounds(w)[0] - D.project(idx).bounds(w)[1]
                == Q(r["gap"])
                > 0
            )
        decisions[str(mask)] = r["status"]
    for mask in range(8):
        # Every feasible separating design must hit every actual collision cut.
        assert decisions[str(mask)] != "SEPARATED" or all(mask & c for c in cuts)
    lower = min(mask.bit_count() for mask in range(8) if all(mask & c for c in cuts))
    upper = min(
        mask.bit_count() for mask in range(8) if decisions[str(mask)] == "SEPARATED"
    )
    assert lower == upper == 2
    e2 = Error((0, 0), ((1, 1),), zero(2))
    opposed = Error((0, 0), ((1, -1),), zero(2))
    a = single((0, 0), e2)
    d = single((0, 1), e2)
    assert solve(a, d)["status"] == "SEPARATED"
    assert (
        solve(single((0, 0), opposed), single((1, 1), opposed))["status"] == "SEPARATED"
    )
    # Same marginals; independent outer box admits collision.
    outer = Error((0, 0), (), ((-1, 1),) * 2)
    assert solve(single((0, 0), outer), single((0, 1), outer))["status"] == "COLLISION"
    # Repeating an identical physical reading and latent is not new information.
    assert solve(single((0, 0), e2), single((1, 1), e2))["status"] == "COLLISION"
    # Different class-specific centers, asymmetric residuals and exact boundary contact.
    eh = Error((Q(1, 10),), (), ((Q(-1, 10), Q(1, 5)),))
    ed = Error((Q(-1, 10),), (), ((Q(0), Q(1, 10)),))
    h = single((0,), eh)
    d = single((Q(2, 5),), ed)
    r = solve(h, d)
    assert r["status"] == "COLLISION" and r["reading"] == ["3/10"]
    assert solve(h, single((Q(401, 1000),), ed))["status"] == "SEPARATED"
    # Exact latent contact at a fractional coordinate, zero residual.
    r = solve(
        single((0,), Error((0,), ((1,),), zero(1))),
        single((Q(1, 3),), Error((0,), (), zero(1))),
    )
    assert r["status"] == "COLLISION" and Q(r["zh"][0]) == Q(1, 3)
    rng = Random(4403)
    checks = 0
    nesting = 0
    for n, p in product((2, 3, 4), b.PROFILES):
        e = b.error(n, p)
        rows = ind.profile(n, p)
        k = len(rows)
        assert (
            e.margins()
            == ind.marginals(rows)
            == m.errors(n, "broad_noisy", tuple(range(k)))
        )
        for site in range(-1, n):
            for _ in range(8):
                a, t, s, d = (
                    lo + (hi - lo) * Q(rng.randint(0, 20), 20)
                    for lo, hi in m.domain(n, site, "broad")
                )
                par = (a, t, s, s * d)
                mech = m.response(n, site, "broad", par)
                assert mech == fe.fe(n, site, "broad", par)
                z = tuple(Q(rng.randint(-10, 10), 10) for _ in e.columns)
                off = e.offset(z)
                assert off == ind.offset(rows, z)
                obs = tuple(
                    x + y + lo + (hi - lo) * Q(rng.randint(0, 10), 10)
                    for x, y, (lo, hi) in zip(mech, off, e.residual, strict=True)
                )
                w = tuple(Q(rng.randint(-5, 5)) for _ in range(k))
                lo, hi = b.image(n, site, p).bounds(w)
                assert lo <= dot(w, obs) <= hi
                assert e.bounds(w) == ind.error_extrema(rows, w)
                checks += 1
        if p == "perfect":
            # For every shared latent value, split perfect offset into common latent and uniform residual.
            common = b.error(n, "common")
            for z in product((Q(-1), Q(-1, 3), Q(0), Q(1, 3), Q(1)), repeat=2):
                exact = e.offset(z)
                base = common.offset(z)
                rem = tuple(x - y for x, y in zip(exact, base, strict=True))
                assert all(
                    lo <= x <= hi
                    for x, (lo, hi) in zip(rem, common.residual, strict=True)
                )
                nesting += 1
    return dict(
        toy_masks=decisions,
        toy_cuts=cuts,
        toy_exact_optimum=lower,
        class_specific_touch="3/10",
        zero_width_exact_latent="1/3",
        signed_projection_checks=checks,
        perfect_common_containment_samples=nesting,
    )


if __name__ == "__main__":
    r = run()
    p = Path(__file__).resolve().parent
    (p / "controls.json").write_text(json.dumps(r, indent=2) + "\n")
    print(json.dumps(r, indent=2))
