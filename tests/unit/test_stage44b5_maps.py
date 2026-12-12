from fractions import Fraction as Q
from copy import deepcopy
from pathlib import Path
import json, gzip
import numpy as np
import pytest
from research.stage44b5 import structural, verify_structural as v, maps, sensitivity
from research.stage44b3 import beam
from research.stage44b4 import population

P = Path(__file__).resolve().parents[2] / "research/stage44b5"


@pytest.mark.parametrize("n", [2, 3, 4])
@pytest.mark.parametrize("p", structural.PROFILES)
def test_width_contract(n, p):
    orig = beam.error(n, p)
    assert structural.err(n, p, Q(1)).margins() == orig.margins()
    assert structural.err(n, p, Q(0)).margins() == ((Q(1, 100), Q(1, 100)),) * len(
        orig.center
    )
    for t in structural.WIDTHS:
        assert structural.err(n, p, t).margins() == v.old.marginals(
            v.err(n, p, t, Q(1, 100))
        )


@pytest.mark.parametrize("p", structural.PROFILES)
def test_translation(p):
    a = structural.query(2, p, 0, Q(1), "full")
    for mu in structural.BIASES:
        r = structural.query(2, p, 0, Q(1), "full", mu)
        assert v.verify(r) == a["status"]


@pytest.mark.parametrize("p", structural.PROFILES)
def test_tampered_receipt(p):
    r = structural.query(2, p, 0, Q(0), "full")
    assert r["status"] == "SEPARATED"
    bad = deepcopy(r)
    bad["gap"] = "0"
    with pytest.raises(ValueError):
        v.verify(bad)


def test_screen_guard():
    def s(n, k, e):
        return dict(
            episodes=n, coverage=maps.m.prop(k, n), selective_error=maps.m.prop(e, k)
        )

    assert maps.selective(s(20, 20, 0)) == "INSUFFICIENT"
    assert maps.selective(s(180, 19, 0)) == "INSUFFICIENT"
    assert maps.selective(s(180, 173, 0)) == "MEETS_SCREEN"
    assert maps.selective(s(180, 180, 40)) == "DOES_NOT_MEET_SCREEN"
    assert maps.selective(s(180, 22, 0)) == "DOES_NOT_MEET_SCREEN"


def test_paired_identical():
    rows = [
        (
            {"site": -1, "n": 2, "profile": "x", "stratum": "grid"},
            {"methods": {"a": {"issued": 0}, "b": {"issued": 0}}},
        )
        for _ in range(40)
    ]
    r = maps.bootstrap(rows, "correct", "a", "b", np.random.default_rng(2))
    assert (
        r["difference"] == 0
        and r["interval95"] == [0, 0]
        and r["interpretation"] == "NO_CLEAR_DIFFERENCE"
    )


@pytest.mark.parametrize("n", [2, 3, 4])
def test_prior_mass(n):
    g = population.grid(n, 5)
    for p in (0.1, 0.5, 0.9):
        for shape in ("uniform", "center"):
            w = sensitivity.weights(n, 5, p, shape)
            assert np.isclose(w.sum(), 1) and np.isclose(w[g["sites"] >= 0].sum(), p)
            assert all(np.isclose(w[g["sites"] == j].sum(), p / n) for j in range(n))


def test_grid9():
    g = sensitivity.grid9(2)
    assert len(g["p"]) == 9**3 + 2 * 9**4
    w = sensitivity.weights(2, 9, 0.5, "uniform")
    assert np.isclose(w.sum(), 1)


def test_archived_scope():
    s = json.loads((P / "structural_summary.json").read_text())
    assert (
        s["queries"] == 972 and sum(s["statuses"].values()) == 972 and s["cells"] == 324
    )
    t = json.loads((P / "sensitivity_summary.json").read_text())
    assert (t["prior_records"], t["budget_records"], t["bias_records"]) == (
        5184,
        648,
        144,
    )
    assert t["baseline_checks"] == 864 and t["prior_odds_checks"] == 3456
