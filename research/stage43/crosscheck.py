"""Independent legacy full-matrix Schur outer cover and fresh equilibrium checks."""

import sys, json
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import random
import model as m
import independent as iv

P = Path(__file__).resolve().parent
sys.path.insert(0, str(P.parent / "stage33"))
from condensed import spring_box
from identifiability import Problem, propose, verify


def run():
    n = 3
    edges = (
        tuple((i, n + i) for i in range(n))
        + tuple((n + i, 2 * n) for i in range(n))
        + ((2 * n, -1),)
    )
    cases = {}
    covers = {}
    for s in range(-1, n):
        lo, hi, fl, fh, g0, g1 = m.rate_bounds(n, s, m.domain(s))
        # Independent per-edge relaxation, not an exact reparameterization.
        bounds = tuple(zip(fl, fh)) + tuple(zip(lo, hi)) + ((g0, g1),)
        a = spring_box(2 * n + 1, n, edges, bounds)
        box, q, rem = a.enclose(a.root())
        check_count = 0
        if box is not None:
            covers[s] = box
        rng = random.Random(43010 + s)
        points = list(m.sample_points(s)) + [
            tuple(Q(rng.randint(-1000, 1000), 1000) for _ in m.domain(s))
            for _ in range(32)
        ]
        for z in points:
            k, f, g = m.rates(n, s, z)
            rates = f + k + (g,)
            p = tuple(2 * (x - l) / (u - l) - 1 for x, (l, u) in zip(rates, bounds))
            exact = tuple(m.DISP * x for x in a.evaluate(p))
            assert exact == m.force(n, s, z) == iv.point(n, s, z)
            if box is not None:
                for i, x in enumerate(exact):
                    r = sum(abs(v[i]) for v in box.generators) * m.DISP
                    c = box.center[i] * m.DISP
                    assert c - r <= x <= c + r
            check_count += 1
        cases[str(s)] = dict(
            points=check_count,
            legacy_cover=box is not None,
            contraction=None if q is None else str(q),
            remainder=None if rem is None else str(rem),
        )
    # Legacy affine Schur root LP on full force rows, after edge relaxation.
    lp = []
    for s in range(n):
        if -1 not in covers or s not in covers:
            lp.append(dict(site=s, status="UNAVAILABLE"))
            continue

        def scaled(x):
            from identifiability import BoxImage

            return BoxImage(
                tuple(v * m.DISP for v in x.center),
                tuple(tuple(v * m.DISP for v in z) for z in x.generators),
            )

        p = Problem(
            scaled(covers[-1]),
            scaled(covers[s]),
            (m.RADIUS,) * 6,
            (m.RADIUS,) * 6,
            (Q(1),) * 6,
        )
        r = propose(p)
        # Legacy verifier API takes problem and receipt; inspect via actual execution.
        assert verify(p, r)
        lp.append(
            dict(
                site=s,
                receipt=r,
                interpretation="outer LP only; overlap is not original-model collision",
            )
        )
    out = dict(
        cases=cases, lp=lp, point_checks=sum(x["points"] for x in cases.values())
    )
    (P / "schur_crosscheck.json").write_text(
        json.dumps(out, indent=2, default=str) + "\n"
    )
    print(json.dumps(out, default=str)[:3000])


if __name__ == "__main__":
    run()
