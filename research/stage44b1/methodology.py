"""Stage44B1: contract-aware research planning, not a qualified classifier."""

from dataclasses import dataclass, fields
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from math import exp, log2
import json


def rational(x):
    if isinstance(x, bool) or not isinstance(x, (int, str, Q)):
        raise ValueError("exact rational required")
    return Q(x)


def box(a, b):
    a, b = map(rational, (a, b))
    if a > b:
        raise ValueError("reversed bounds")
    return a, b


def image(point, error):
    x = rational(point)
    a, b = box(*error)
    return x + a, x + b


def overlap(a, b):
    a, b = box(*a), box(*b)
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return lo if lo <= hi else None


def candidates(points, y, error):
    y = rational(y)
    e = box(*error)
    return tuple(
        i for i, x in enumerate(points) if (lambda v: v[0] <= y <= v[1])(image(x, e))
    )


def entropy(xs):
    if not xs:
        raise ValueError("empty population")
    return -sum((n / len(xs)) * log2(n / len(xs)) for n in Counter(xs).values())


@dataclass(frozen=True)
class Readiness:
    credible_support: bool
    validated_likelihood: bool
    credible_quantiles: bool
    small_bias_noise: bool
    adequate_budget: bool
    validated_prediction: bool

    def __post_init__(self):
        if any(type(getattr(self, f.name)) is not bool for f in fields(self)):
            raise ValueError("readiness flags must be boolean")


def select(goal, readiness, certificate="UNKNOWN"):
    """Recommendations are conditional, not a universal ranking.
    A supplied certificate is a status, not a verification of evidence.
    """
    if not isinstance(readiness, Readiness):
        raise ValueError("invalid readiness")
    if goal not in (
        "worst_case_design",
        "parameter_inference",
        "prediction",
        "calibration",
    ):
        raise ValueError("unknown goal")
    if certificate not in ("UNKNOWN", "SEPARATED", "COLLISION", "OUT_OF_CONTRACT"):
        raise ValueError("unknown certificate")
    r = readiness
    if certificate == "OUT_OF_CONTRACT":
        return {"eligible": [], "action": "REVISE_CONTRACT"}
    if goal == "worst_case_design":
        if not r.credible_support:
            return {"eligible": [], "action": "ESTABLISH_SUPPORT"}
        if certificate == "COLLISION":
            return {"eligible": ["CID"], "action": "REDESIGN_OR_REPORT_AMBIGUITY"}
        if certificate == "SEPARATED":
            return {"eligible": ["CID"], "action": "CHECK_CERTIFICATE_AND_CONTRACT"}
        return {
            "eligible": ["CID"],
            "action": "RUN_VERIFIED_ORACLE" if r.adequate_budget else "REPORT_UNKNOWN",
        }
    if goal == "prediction" and not r.validated_prediction:
        return {"eligible": [], "action": "VALIDATE_ON_HELD_OUT_OBSERVATIONS"}
    methods = []
    if r.small_bias_noise:
        methods.append("RM")
    if r.validated_likelihood and r.adequate_budget:
        methods.append("BMU")
    if r.credible_quantiles and r.adequate_budget:
        methods.append("EDMF")
    return {
        "eligible": methods,
        "action": "COMPARE_FOR_GOAL" if methods else "REVIEW_ASSUMPTIONS_OR_BUDGET",
    }


def controls():
    h, d, y, e = Q(10), Q(12), Q(12), (Q(1), Q(3))
    true_image, alt_image = image(h, e), image(d, e)
    # Exact correlated support contrast, y1-y0 constant within each class.
    joint_contrasts = (Q(0), Q(1))
    p = Q(19, 20)
    hpop = [(0, 0), (0, 1), (2, 0), (2, 1)]
    dpop = [(0, 2), (0, 2), (2, 2), (2, 2)]

    def design(h, d):
        return [
            {
                "row": i,
                "entropy_bits": entropy([x[i] for x in h + d]),
                "disjoint": not bool({x[i] for x in h} & {x[i] for x in d}),
            }
            for i in (0, 1)
        ]

    return {
        "bias": {
            "rm_choice": min(range(2), key=lambda i: (y - (h, d)[i]) ** 2),
            "bounded_candidates": candidates((h, d), y, e),
            "response_sets": [true_image, alt_image],
            "collision": overlap(true_image, alt_image),
        },
        "joint": {
            "marginal_overlap": [overlap((0, 1), (0, 1)), overlap((0, 1), (1, 2))],
            "contrasts": joint_contrasts,
            "disjoint": joint_contrasts[0] != joint_contrasts[1],
        },
        "gaussian": {"posterior_H_at_y0": 1 / (1 + exp(-2)), "supports_overlap": True},
        "coverage": {
            "independent": p * p,
            "disjoint_failures": 2 * p - 1,
            "coincident_failures": p,
            "union_bound": 2 * p - 1,
        },
        "entropy": [
            design(hpop, dpop),
            design([(i, 0) for i in range(4)], [(i, 1) for i in range(4)]),
        ],
    }


def main():
    print(json.dumps(controls(), indent=2, default=str))


if __name__ == "__main__":
    main()
