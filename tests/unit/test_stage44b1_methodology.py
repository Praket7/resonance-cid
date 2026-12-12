from fractions import Fraction as Q
from itertools import product, combinations_with_replacement
import pytest
from research.stage44b1.methodology import (
    box,
    image,
    overlap,
    candidates,
    Readiness,
    select,
    controls,
)


def test_exact_interval_intersection():
    grid = [Q(i, 2) for i in range(-4, 5)]
    boxes = list(combinations_with_replacement(grid, 2))
    for a, b in product(boxes, repeat=2):
        result = overlap(a, b)
        common = [x for x in grid if a[0] <= x <= a[1] and b[0] <= x <= b[1]]
        assert (result is None) == (not common)
        if common:
            assert result == min(common)


def test_membership_exhaustive():
    grid = [Q(i, 2) for i in range(-2, 3)]
    for a, b in combinations_with_replacement(grid, 2):
        for y in grid:
            assert candidates(grid, y, (a, b)) == tuple(
                i for i, x in enumerate(grid) if a <= y - x <= b
            )


def test_exact_controls():
    c = controls()
    assert c["bias"]["rm_choice"] == 1 and c["bias"]["bounded_candidates"] == (0,)
    assert c["bias"]["collision"] == 13
    assert c["joint"]["marginal_overlap"] == [0, 1] and c["joint"]["disjoint"]
    assert (
        0.88 < c["gaussian"]["posterior_H_at_y0"] < 0.89
        and c["gaussian"]["supports_overlap"]
    )
    assert c["coverage"] == {
        "independent": Q(361, 400),
        "disjoint_failures": Q(9, 10),
        "coincident_failures": Q(19, 20),
        "union_bound": Q(9, 10),
    }
    assert c["entropy"][1] == [
        {"row": 0, "entropy_bits": 2.0, "disjoint": False},
        {"row": 1, "entropy_bits": 1.0, "disjoint": True},
    ]
    assert (
        c["entropy"][0][0]["disjoint"] is False
        and c["entropy"][0][1]["disjoint"] is True
    )


@pytest.mark.parametrize("flags", list(product([False, True], repeat=6)))
def test_decision_contracts(flags):
    r = Readiness(*flags)
    for goal, status in product(
        ("worst_case_design", "parameter_inference", "prediction", "calibration"),
        ("UNKNOWN", "SEPARATED", "COLLISION", "OUT_OF_CONTRACT"),
    ):
        d = select(goal, r, status)
        if status == "OUT_OF_CONTRACT":
            assert d == {"eligible": [], "action": "REVISE_CONTRACT"}
            continue
        if goal == "worst_case_design":
            assert ("CID" in d["eligible"]) == r.credible_support
            assert not set(d["eligible"]) & {"RM", "BMU", "EDMF"}
            if r.credible_support and status == "UNKNOWN" and not r.adequate_budget:
                assert d["action"] == "REPORT_UNKNOWN"
            if r.credible_support and status == "COLLISION":
                assert d["action"] == "REDESIGN_OR_REPORT_AMBIGUITY"
        elif goal == "prediction" and not r.validated_prediction:
            assert d["eligible"] == []
        else:
            assert ("RM" in d["eligible"]) == r.small_bias_noise
            assert ("BMU" in d["eligible"]) == (
                r.validated_likelihood and r.adequate_budget
            )
            assert ("EDMF" in d["eligible"]) == (
                r.credible_quantiles and r.adequate_budget
            )


def test_invalid():
    for a, b in [(1, 0), (float("nan"), 1), (True, 1)]:
        with pytest.raises(ValueError):
            box(a, b)
    with pytest.raises(ValueError):
        Readiness(1, False, False, False, False, False)
    r = Readiness(True, True, True, True, True, True)
    with pytest.raises(ValueError):
        select("bad", r)
    with pytest.raises(ValueError):
        select("calibration", r, "bad")
