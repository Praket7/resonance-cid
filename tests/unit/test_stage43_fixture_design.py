import sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import json, random, copy
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "research" / "stage43"))
import model as m
import independent as iv
import refine as ref
import validated_cid as guarded
from experiment import master


@pytest.mark.parametrize("n", [3, 5, 8])
def test_force_equilibrium_and_reciprocity(n):
    rng = random.Random(43021 + n)
    for s in (-1, 0, n - 1):
        for _ in range(3):
            p = tuple(Q(rng.randint(-100, 100), 100) for _ in m.domain(s))
            assert m.force(n, s, p) == iv.point(n, s, p)


@pytest.mark.parametrize("n", [3, 5, 8])
def test_exact_force_and_ratio_containment(n):
    rng = random.Random(43031 + n)
    for s in (-1, 0, n - 1):
        box = m.domain(s)
        for method in ("monotone", "generic"):
            I = m.intervals(n, s, box, method)
            for _ in range(5):
                p = tuple(Q(rng.randint(-100, 100), 100) for _ in box)
                f = m.force(n, s, p)
                assert all(a <= v <= b for v, (a, b) in zip(f, I))
                for j in range(3):
                    r, t = rng.sample(range(len(f)), 2)
                    R = ref.observed_ratio(n, s, box, r, t)
                    if R is None:
                        continue
                    for e1, e2 in product((-m.RADIUS, m.RADIUS), repeat=2):
                        assert R[0] <= (abs(f[r]) + e1) / (abs(f[t]) + e2) <= R[1]


@pytest.mark.parametrize("n", [3, 5, 8])
def test_full_catalog_separation_and_budget(n):
    full = m.rows_for(n, (1 << (3 * n)) - 1)
    for site in range(n):
        r = m.oracle(n, site, full, budget=1)
        assert r["status"] == "SEPARATED"
        iv.check_receipt(
            n,
            dict(r, site=site, rows=full, method="monotone"),
            __import__("collections").Counter(),
        )
    assert m.oracle(n, 0, full, budget=0)["status"] == "UNKNOWN"


@pytest.mark.parametrize("n", [3, 5, 8])
def test_true_ambiguity(n):
    r = m.ambiguity(n)
    assert iv.full_force(iv.vec(r["kh"]), iv.vec(r["fh"]), Q(r["g"])) == iv.full_force(
        iv.vec(r["kd"]), iv.vec(r["fd"]), Q(r["g"])
    )


def test_cut_logic_and_cost():
    r = m.witness(3, 0, (Q(0),) * 3, (Q(0),) * 4)
    assert iv.check_cut(3, r) == r["cut"]
    assert master(3, [r["cut"]], "count")["value"] == 1
    assert master(3, [0], "count")["status"] == "INFEASIBLE"


def test_negative_mutations():
    r = m.oracle(3, 0, 1, budget=1)
    bad = dict(r, site=0, rows=1, method="monotone")
    bad = copy.deepcopy(bad)
    bad["tree"][-1] = str(Q(bad["tree"][-1]) + 1)
    with pytest.raises(ValueError):
        iv.check_receipt(3, bad, __import__("collections").Counter())
    w = m.witness(3, 0, (Q(0),) * 3, (Q(0),) * 4)
    w["cut"] ^= 1
    with pytest.raises(ValueError):
        iv.check_cut(3, w)


@pytest.mark.parametrize("bad", [(), (0,), (0, 1, 2), (1, 0)])
def test_shared_condition_domain_guard(bad):
    with pytest.raises(ValueError):
        guarded.pair([0], [1], [0], [0], [0], bad, (0, 1))


def test_ragged_rank_guard():
    with pytest.raises(ValueError):
        guarded.rank([[1, 2], [3]])
    assert guarded.rank([[1, 2], [2, 4]]) == 1
    assert guarded.rank([]) == 0


def test_correlated_error_counterexample():
    # Same coordinate marginals, disjoint correlated observation sets.
    # H={(u,u)}; D={(v,v+1)}; both latent in [0,1].
    # x equality forces u=v; y equality would require u=v+1.
    assert set(range(2)) & set(range(2))
    assert set(range(2)) & set(range(1, 3))
    assert all((u, u) != (v, v + 1) for u, v in product((0, 1), repeat=2))
