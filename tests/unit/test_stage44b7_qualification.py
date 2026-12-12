from fractions import Fraction as Q
from itertools import product
from random import Random
from copy import deepcopy
from pathlib import Path
import json
import numpy as np
import pytest
from research.stage44b7 import engine, legacy, new_model, independent as v

P = Path(__file__).resolve().parents[2] / "research/stage44b7"


@pytest.mark.parametrize("t", v.LEG + v.FRESH)
def test_assembly(t):
    m = legacy if t in v.LEG else new_model
    el, H, V, F, loads, rows = m.structure(t)
    ee, h, w, f, rr, ll = v.elements(t)
    assert (tuple(el), H, V, F, loads, rows) == (tuple(ee), h, w, f, ll, rr)
    for j in (-1,) + v.SITES[t]:
        c = (Q(0),) * len(m.root(t, j))
        assert m.matrix(t, j, c) == v.K(t, j, c)
        assert m.response(t, j, c) == v.response(t, j, c)


@pytest.mark.parametrize("t", v.LEG + v.FRESH)
def test_verified_energy_and_quadratic(t):
    m = legacy if t in v.LEG else new_model
    E = engine.Engine(m)
    rng = Random(447001)
    for j in (-1,) + v.SITES[t]:
        for box in (m.root(t, j), tuple((a, (a + b) / 2) for a, b in m.root(t, j))):
            assert m.relative_bound(t, j, box) == v.relative(t, j, box)
            enc = E.enclosure(t, j, box)
            other = v.enclosure(t, j, box)
            assert enc[:7] == other
            c, G, r, *_ = enc
            n = len(box)
            # True polynomial uses z_i, 2*z_i^2-1, and z_i*z_j.
            for _ in range(3):
                p = tuple(a + (b - a) * Q(rng.randrange(21), 20) for a, b in box)
                z = tuple((2 * x - a - b) / (b - a) for x, (a, b) in zip(p, box))
                vgen = (
                    z
                    + tuple(2 * x * x - 1 for x in z)
                    + tuple(z[i] * z[k] for i in range(n) for k in range(i + 1, n))
                )
                y = m.response(t, j, p)
                assert y == v.response(t, j, p)
                assert all(
                    abs(a - b - sum(x * g[i] for x, g in zip(vgen, G))) <= r[i]
                    for i, (a, b) in enumerate(zip(y, c))
                )


@pytest.mark.parametrize("t", v.LEG + v.FRESH)
def test_tamper(t):
    pre = "recovery" if t in v.LEG else "fresh"
    d = v.read(f"{pre}_pairs_{t}.json.gz")
    for status in ("COLLISION", "SEPARATED"):
        r = next(x for x in d["records"] if x["status"] == status and x["rows"])
        e = v.error(t, r["profile"], Q(r["width"]), r["rows"])
        b = deepcopy(r)
        if status == "COLLISION":
            b["tree"]["ph"][0] = "2"
        else:

            def corrupt(x):
                if x["kind"] == "separated":
                    x["gap"] = "0"
                    return True
                return any(corrupt(y) for y in x.get("children", []))

            assert corrupt(b["tree"])
        with pytest.raises(ValueError):
            v.verify(t, -1, r["site"], tuple(r["rows"]), e, e, b)


@pytest.mark.parametrize("t", v.FRESH)
def test_frozen_full_scope(t):
    d = v.read(f"fresh_pairs_{t}.json.gz")
    assert all(r["status"] == "OPTIMAL" for r in d["designs"])
    assert len(d["benchmark"]) == 36
    assert all(
        d["records"][b["receipt"]]["status"] == "SEPARATED"
        for b in d["benchmark"]
        if b["design"] == "full"
    )


def test_recovery_scope():
    d = json.loads((P / "summary.json").read_text())
    assert d["recovery_observation_transitions"] == {
        "COLLISION->COLLISION": 249,
        "SEPARATED->SEPARATED": 521,
        "UNKNOWN->SEPARATED": 54,
        "UNKNOWN->COLLISION": 8,
    }
    assert d["scope"]["fresh/episodes"] == 96 and d["scope"]["fresh/methods"] == 1456


def test_sqrt_outward():
    for x in (Q(0), Q(1, 3), Q(2), Q(10**20, 3), Q(1, 10**30)):
        assert engine.sqrtup(x) ** 2 >= x and engine.sqrtup(x) == v.sqrtup(x)
