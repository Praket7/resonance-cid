from fractions import Fraction as Q
from itertools import product
from copy import deepcopy
from pathlib import Path
from random import Random
import gzip, json
import numpy as np
import pytest
from research.stage44b6 import model as m, oracle as o, independent as v

P = Path(__file__).resolve().parents[2] / "research/stage44b6"


@pytest.mark.parametrize("t", m.TOPO)
def test_elements_and_spd(t):
    el, H, V, F, loads, rows = m.structure(t)
    ee, h, w, f, rr, ll = v.elements(t)
    assert (tuple(el), H, V, F, loads, rows) == (tuple(ee), h, w, f, ll, rr)
    v.ldl(
        v.add(
            *(v.mul(x, Q(72, 100)) for x in ee),
            v.mul(h, Q(9, 10)),
            v.mul(w, Q(9, 10)),
            f,
        )
    )


@pytest.mark.parametrize("t", m.TOPO)
def test_rigid_element_modes(t):
    d = 2 if t == "truss" else 3
    xy = (
        ((0, 0), (3, 0), (0, 4), (3, 4)) if d == 2 else ((0, 0), (2, 0), (0, 2), (2, 2))
    )
    rigid = [tuple(Q(i % d == j) for i in range(4 * d)) for j in (0, 1)]
    rigid.append(
        tuple(Q(x) for a, b in xy for x in ((-b, a) if d == 2 else (-b, a, 1)))
    )
    for A in m.structure(t)[0]:
        for r in rigid:
            assert not any(m.mv(A, r))


@pytest.mark.parametrize("t", m.TOPO)
def test_response_and_enclosure(t):
    rng = Random(446991)
    for j in (-1,) + m.SITES[t]:
        root = m.root(t, j)
        for box in (root, tuple((a, (a + b) / 2) for a, b in root)):
            enc = o.enclose(t, j, box)
            assert enc == v.enclosure(t, j, box) and enc is not None
            c, G, rem, q = enc
            assert q < 1
            for _ in range(8):
                p = tuple(a + (b - a) * Q(rng.randint(0, 20), 20) for a, b in box)
                y = m.response(t, j, p)
                assert y == v.response(t, j, p)
                z = tuple((2 * x - a - b) / (b - a) for x, (a, b) in zip(p, box))
                assert all(
                    abs(yi - ci - sum(s * g[i] for s, g in zip(z, G))) <= rem[i]
                    for i, (yi, ci) in enumerate(zip(y, c))
                )
                assert np.allclose(
                    m.fast(t, j, np.array(p, float)),
                    np.array(y, float),
                    atol=1e-10,
                    rtol=1e-12,
                )


@pytest.mark.parametrize("t", m.TOPO)
def test_tamper_receipts(t):
    with gzip.open(P / f"pairs_{t}.json.gz", "rt") as f:
        data = json.load(f)
    for status in ("COLLISION", "SEPARATED"):
        r = next(r for r in data["records"] if r["status"] == status and r["rows"])
        e = v.error(t, r["profile"], Q(r["width"]), r["rows"])
        bad = deepcopy(r)
        if status == "COLLISION":
            bad["tree"]["ph"][0] = "2"
        else:

            def corrupt(x):
                if x["kind"] == "separated":
                    x["gap"] = "0"
                    return True
                return any(corrupt(y) for y in x.get("children", []))

            assert corrupt(bad["tree"])
        with pytest.raises(ValueError):
            v.verify(t, -1, r["site"], tuple(r["rows"]), e, e, bad)


@pytest.mark.parametrize("t", m.TOPO)
def test_budget_and_missing_child(t):
    with gzip.open(P / f"pairs_{t}.json.gz", "rt") as f:
        d = json.load(f)
    r = next(r for r in d["records"] if r["tree"]["kind"] == "split")
    e = v.error(t, r["profile"], Q(r["width"]), r["rows"])
    for field in ("nodes", "children"):
        b = deepcopy(r)
        if field == "nodes":
            b["nodes"] = 16
        else:
            b["tree"]["children"].pop()
        with pytest.raises(ValueError):
            v.verify(t, -1, r["site"], tuple(r["rows"]), e, e, b)


@pytest.mark.parametrize("t", m.TOPO)
def test_archived_pair_replay(t):
    with gzip.open(P / f"pairs_{t}.json.gz", "rt") as f:
        d = json.load(f)
    r = v.verify_pairs(t, d)
    assert sum(r["benchmark"].values()) == 36 and r["design_objectives"] == 4


def test_scope():
    d = json.loads((P / "summary.json").read_text())
    assert (
        d["episodes"] == 96
        and d["acquisitions"] == 208
        and d["bias_controls"] == 16
        and d["methods"] == 1456
    )
    for t in m.TOPO:
        assert (
            d["diagnostic"][t]["unknown_pair_queries"]
            == d["diagnostic"][t]["unknown_at_node_budget"]
        )
