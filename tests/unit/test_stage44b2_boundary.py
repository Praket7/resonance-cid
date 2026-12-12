from fractions import Fraction as Q
from pathlib import Path
from copy import deepcopy
from types import SimpleNamespace
import json
import pytest
from research.stage44b2 import model as m, oracle as o, independent as f
from research.stage44b2.controls import run

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def records():
    return json.loads((ROOT / "research/stage44b2/receipts.json").read_text())[
        "records"
    ]


def test_all_controls():
    r = run()
    assert r["vertex_crosschecks"] > 0 and r["interior_crosschecks"] == 384
    assert r["signed_direction_checks"] == 384 and r["homogeneous_closed_form"] == 9
    assert r["fixed_limit_checks"] == 36 and len(r["pinned"]) == 9
    assert r["exact_compensation"]["translation_compliance_difference"] != 0
    assert r["fixed_model_misspecification"]["gap"] > 0


def test_full_independent_replay(records):
    r = f.verify_all(records)
    assert r["counts"] == {"SEPARATED": 91, "COLLISION": 125}
    assert r["nested_comparisons"] == 630


@pytest.mark.parametrize("name", m.DESIGNS)
def test_rows(name):
    for n in (2, 3, 4):
        assert m.subset(n, name) == f.expected_rows(n, name)


@pytest.mark.parametrize("reg", m.REGIMES)
def test_vertices_valid(reg):
    for n in (2, 3, 4):
        for site in range(-1, n):
            assert m.vertices(n, site, reg) == f.corners(n, site, reg)
            assert all(m.point(n, site, reg, p) == p for p in m.vertices(n, site, reg))


@pytest.mark.parametrize(
    "case",
    [
        (1, -1, "fixed"),
        (2, 2, "fixed"),
        (2, -2, "fixed"),
        (2, -1, "correlated"),
        (True, 0, "fixed"),
    ],
)
def test_unsupported(case):
    with pytest.raises(ValueError):
        m.domain(*case)


def test_invalid_point_and_rows():
    for p in [
        (Q(-1), 0, 1, 0),
        (0, 0, 0, 0),
        (0, 0, 1, Q(1, 4)),
        (0, 0, 1),
        (0, 0, 1.0, 0),
    ]:
        with pytest.raises(ValueError):
            m.response(2, -1, "fixed", p)
    for idx in [(0, 0), (-1,), (12,), (True,)]:
        with pytest.raises(ValueError):
            m.errors(2, "fixed", idx)
    with pytest.raises(ValueError):
        m.subset(2, "missing")
    with pytest.raises(ValueError):
        o.solve(2, -1, "fixed", "full")


@pytest.mark.parametrize(
    "field,value",
    [
        ("gap", "0"),
        ("gap", "-1"),
        ("w", ["0"]),
        ("rows", []),
        ("status", "INVALID"),
        ("method", "unverified"),
    ],
)
def test_tampered_sep(records, field, value):
    r = deepcopy(next(x for x in records if x["status"] == "SEPARATED"))
    r[field] = value
    with pytest.raises((ValueError, KeyError)):
        f.verify(r)


@pytest.mark.parametrize(
    "field,value",
    [
        ("reading", ["99999"]),
        ("healthy", ["-1", "0", "1", "0"]),
        ("damaged", ["0", "0", "1", "0"]),
        ("method", "marginal"),
    ],
)
def test_tampered_collision(records, field, value):
    r = deepcopy(next(x for x in records if x["status"] == "COLLISION" and x["rows"]))
    r[field] = value
    with pytest.raises((ValueError, KeyError)):
        f.verify(r)


def test_no_missing_or_duplicate_receipt(records):
    with pytest.raises(ValueError):
        f.verify_all(records[:-1])
    with pytest.raises(ValueError):
        f.verify_all(records + [records[0]])


def test_solver_failure_is_unknown(records, monkeypatch):
    r = next(x for x in records if x["method"] == "joint_direction")
    monkeypatch.setattr(o, "linprog", lambda *a, **k: SimpleNamespace(success=False))
    res = o.solve(r["n"], r["site"], r["regime"], r["design"])
    assert res["status"] == "UNKNOWN"
    assert f.verify(res) == "UNKNOWN"


def test_exact_support_asymmetry():
    e = ((Q(-2, 1000), Q(4, 1000)),)
    assert m.directional_bounds(((Q(3),),), e, (Q(-1),)) == (
        Q(-3004, 1000),
        Q(-2998, 1000),
    )
    assert m.common_reading((Q(0),), (Q(6, 1000),), e) == (Q(4, 1000),)
