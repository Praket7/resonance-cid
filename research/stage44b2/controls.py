"""Original-model controls and cross-checks. Deterministic rational examples only."""

from fractions import Fraction as Q
from itertools import product
from random import Random
from pathlib import Path
import json
from research.stage44b2 import model as m, independent as f


def run():
    rng = Random(44102)
    nv = ni = nd = 0
    for n, reg in product((2, 3, 4), m.REGIMES):
        for site in range(-1, n):
            vs = m.vertices(n, site, reg)
            for p in vs:
                assert m.response(n, site, reg, p) == f.fe(n, site, reg, p)
                nv += 1
            for _ in range(8):
                a, b, s, d = (
                    lo + (hi - lo) * Q(rng.randint(1, 19), 20)
                    for lo, hi in m.domain(n, site, reg)
                )
                p = (a, b, s, s * d)
                y = m.response(n, site, reg, p)
                assert y == f.fe(n, site, reg, p)
                ni += 1
                # Arbitrary signed direction with admissible deterministic asymmetric error.
                idx = m.subset(n, "full")
                e = m.errors(n, reg, idx)
                w = tuple(Q(rng.randint(-3, 3)) for _ in idx)
                obs = tuple(
                    v + lo + (hi - lo) * Q(rng.randint(0, 10), 10)
                    for v, (lo, hi) in zip(y, e, strict=True)
                )
                lo, hi = m.directional_bounds(m.vertex_responses(n, site, reg), e, w)
                assert lo <= m.dot(obs, w) <= hi
                nd += 1
    # Homogeneous fixed beam, two tip loads and their superposition.
    hom = 0
    for n, (P, M) in product((2, 3, 4), ((100, 0), (0, 40000), (100, 40000))):
        EI = Q(20 * 10**9)
        L = 400 * n
        u, _ = f.stiffness_solution((EI,) * n, Q(0), Q(0), P, M)
        assert u[-2] == Q(P * L**3, 3 * EI) + Q(M * L**2, 2 * EI)
        assert u[-1] == Q(P * L**2, 2 * EI) + Q(M * L, EI)
        hom += 1
    # Exact fixed-limit sequence, no artificial infinite stiffness.
    fixed_limit = 0
    for n, site in product((2, 3, 4), (-1, 0)):
        EI = tuple(
            Q((20 + j % 2) * 10**9) * (Q(3, 4) if j == site else 1) for j in range(n)
        )
        for P, M in m.LOADS:
            u0, _ = f.stiffness_solution(EI, Q(0), Q(0), P, M)
            u1, _ = f.stiffness_solution(EI, Q(1, 1000), Q(1, 50000000), P, M)
            for k in (2, 10, 100):
                u, _ = f.stiffness_solution(
                    EI, Q(1, 1000 * k), Q(1, 50000000 * k), P, M
                )
                assert all(
                    (x - z) * k == y - z for x, y, z in zip(u, u1, u0, strict=True)
                )
                fixed_limit += 1
    # Pin with root vertical restraint but no rotational spring:
    # affine rigid-body rotation is in the stiffness nullspace.
    pin = []
    for n in (2, 3, 4):
        K, fixed = f.assemble(tuple(Q(20 * 10**9) for _ in range(n)), a=Q(0), b=None)
        v = tuple(Q(400 * (i // 2) if i % 2 == 0 else 1) for i in range(len(K)))
        assert fixed == (0,) and all(f.dot(row, v) == 0 for row in K)
        for P, M in ((100, 0), (0, 40000), (100, -100 * 400 * n)):
            force = [Q(0)] * len(K)
            force[-2:] = [Q(P), Q(M)]
            work = f.dot(force, v)
            assert work == P * 400 * n + M
            try:
                f.stiffness_solution(
                    tuple(Q(20 * 10**9) for _ in range(n)), Q(0), None, P, M
                )
            except ValueError:
                pass
            else:
                raise AssertionError("singular pinned system accepted")
            pin.append(
                dict(
                    n=n,
                    P=P,
                    M=M,
                    rigid_mode_work=str(work),
                    outcome="inconsistent" if work else "nonunique",
                )
            )
    # Physically different admitted models, exactly identical noise-free tip deflection.
    n = 2
    site = 1
    reg = "broad"
    idx = m.subset(n, "tip_F_w")[0]
    h = (Q(1, 1000), Q(1, 50000000), Q(1), Q(0))
    d0 = (h[0], h[1], h[2], Q(1, 4))
    delta = f.fe(n, site, reg, d0)[idx] - f.fe(n, -1, reg, h)[idx]
    d = (d0[0] - delta / 100, *d0[1:])
    yh = f.fe(n, -1, reg, h)[idx]
    yd = f.fe(n, site, reg, d)[idx]
    assert yh == yd and d[0] != h[0]
    assert m.response(n, -1, reg, h)[idx] == m.response(n, site, reg, d)[idx] == yh
    # Misspecified fixed root: true compliant healthy observation cannot be admitted.
    reading = f.fe(n, -1, reg, h)[0] + Q(1, 1000)
    fixed_root = f.corner_fe(n, -1, "fixed")
    lo = min(v[0] for v in fixed_root) - Q(2, 1000)
    hi = max(v[0] for v in fixed_root) + Q(4, 1000)
    assert reading > hi
    # Asymmetric error equality at threshold is actual overlap.
    e = ((Q(-2, 1000), Q(4, 1000)),)
    y = m.common_reading((Q(0),), (Q(6, 1000),), e)
    assert y == (Q(4, 1000),)
    assert m.common_reading((Q(0),), (Q(6001, 1000000),), e) is None
    return dict(
        vertex_crosschecks=nv,
        interior_crosschecks=ni,
        signed_direction_checks=nd,
        homogeneous_closed_form=hom,
        fixed_limit_checks=fixed_limit,
        pinned=pin,
        exact_compensation=dict(
            n=n,
            site=site,
            regime=reg,
            healthy=h,
            damaged=d,
            tip_reading=yh,
            translation_compliance_difference=d[0] - h[0],
        ),
        fixed_model_misspecification=dict(
            actual_healthy_root_reading=reading,
            fixed_admitted_interval=(lo, hi),
            gap=reading - hi,
        ),
        asymmetric_equality_reading=y[0],
    )


if __name__ == "__main__":
    p = Path(__file__).resolve().parent
    out = run()
    (p / "controls.json").write_text(json.dumps(out, default=str, indent=2) + "\n")
    print(json.dumps(out, default=str, indent=2))
