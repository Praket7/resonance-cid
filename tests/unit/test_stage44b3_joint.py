from fractions import Fraction as Q
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
import json
import pytest
from research.stage44b3 import joint, beam, independent as ind
from research.stage44b3.controls import run, single
from research.stage44b2 import model as m

P = Path(__file__).resolve().parents[2] / "research"


@pytest.fixture(scope="module")
def data():
    return json.loads((P / "stage44b3/receipts.json").read_text())


@pytest.fixture(scope="module")
def base():
    return json.loads((P / "stage44b2/receipts.json").read_text())["records"]


def test_controls():
    r = run()
    assert (
        r["toy_exact_optimum"] == 2
        and r["signed_projection_checks"] == 480
        and r["perfect_common_containment_samples"] == 75
    )


def test_replay(data, base):
    r = ind.verify_all(data, base)
    assert r["records"] == 517 and r["statuses"] == {"COLLISION": 321, "SEPARATED": 196}
    assert (
        r["design_status"] == {"OPTIMAL": 24, "IMPOSSIBLE": 6}
        and r["enumerated_masks"] == 13440
    )


@pytest.mark.parametrize("n", [2, 3, 4])
@pytest.mark.parametrize("p", beam.PROFILES)
def test_marginals(n, p):
    assert beam.error(n, p).margins() == m.errors(
        n, "broad_noisy", tuple(range(len(m.rows(n))))
    )


@pytest.mark.parametrize(
    "args",
    [
        ((0,), ((1, 2),), ((0, 0),)),
        ((0,), (), ((1, 0),)),
        ((0, 0), (), ((0, 1),)),
        ((float("nan"),), (), ((0, 0),)),
        ((True,), (), ((0, 0),)),
    ],
)
def test_malformed_error(args):
    with pytest.raises(ValueError):
        joint.Error(*args)


def test_latent_dimension_and_domain():
    e = joint.Error((0, 0), ((1, 1),), ((0, 0),) * 2)
    for z in [(), (2,), (0, 0), (True,)]:
        with pytest.raises(ValueError):
            e.offset(z)
    for idx in [(0, 0), (2,), (-1,), (True,)]:
        with pytest.raises(ValueError):
            e.project(idx)
    with pytest.raises(ValueError):
        joint.Image(((0,),), ((),), e)
    with pytest.raises(ValueError):
        beam.error(2, "unknown")
    with pytest.raises(ValueError):
        beam.query(2, -1, "common", (0,))


def test_solver_unknown(monkeypatch):
    e = joint.Error((0, 0), ((1, 1),), ((0, 0),) * 2)
    monkeypatch.setattr(
        joint, "linprog", lambda *a, **k: SimpleNamespace(success=False)
    )
    assert joint.solve(single((0, 0), e), single((0, 1), e)) == {
        "status": "UNKNOWN",
        "method": "unverified",
    }


@pytest.mark.parametrize(
    "field,val",
    [
        ("gap", "0"),
        ("w", ["0"]),
        ("rows", [-1]),
        ("profile", "invalid"),
        ("status", "bad"),
    ],
)
def test_bad_separation(data, field, val):
    r = deepcopy(next(x for x in data["records"] if x["status"] == "SEPARATED"))
    r[field] = val
    with pytest.raises((ValueError, KeyError)):
        ind.verify(r)


@pytest.mark.parametrize(
    "field,val",
    [
        ("zh", ["2", "0"]),
        ("zd", []),
        ("reading", ["10000"]),
        ("healthy", ["0", "0", "1", "0"]),
        ("rows", [0, 0]),
    ],
)
def test_bad_collision(data, field, val):
    r = deepcopy(
        next(
            x
            for x in data["records"]
            if x["status"] == "COLLISION" and x["rows"] and x["profile"] == "common"
        )
    )
    r[field] = val
    with pytest.raises((ValueError, KeyError)):
        ind.verify(r)


@pytest.mark.parametrize(
    "kind", ["cut", "bound", "upper", "missing", "duplicate", "wrong_reference"]
)
def test_bad_design(data, base, kind):
    d = deepcopy(data)
    opt = next(x for x in d["designs"] if x["status"] == "OPTIMAL")
    if kind == "cut":
        opt["cuts"][0]["mask"] ^= 1
    elif kind == "bound":
        opt["lower"] += 1
    elif kind == "upper":
        opt["upper_receipts"] = []
    elif kind == "missing":
        d["benchmark"].pop()
    elif kind == "duplicate":
        d["records"].append(d["records"][0])
    else:
        opt["cuts"][0]["receipt"] = -1
    with pytest.raises((ValueError, KeyError)):
        ind.verify_all(d, base)


def test_cut_masks_avoid_selected_groups(data):
    for r in data["records"]:
        if r["status"] == "COLLISION":
            assert beam.cut(r) == ind.cut_from(r)
            assert all(
                not (beam.cut(r) >> i & 1)
                for i, rs in enumerate(beam.groups(r["n"]))
                if set(rs) <= set(r["rows"])
            )
