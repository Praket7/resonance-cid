"""Stage43 guarded adapter; frozen Stage41M implementation is unchanged."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage41m"))
import cid as legacy


def domain(x):
    v = tuple(Fraction(a) for a in x)
    if len(v) != 2 or v[0] > v[1]:
        raise ValueError("invalid domain")
    return v


def pair(a, d, b, rh, rd, th, td):
    return legacy.pair(a, d, b, rh, rd, domain(th), domain(td))


def intersect(a, b, r, y, interval):
    return legacy.intersect(a, b, r, y, domain(interval))


def rounded_radius(a, b, qa, qb, interval, measurement, model):
    return legacy.rounded_radius(a, b, qa, qb, domain(interval), measurement, model)


def rank(rows):
    a = tuple(tuple(Fraction(v) for v in row) for row in rows)
    if a and any(len(r) != len(a[0]) for r in a):
        raise ValueError("ragged matrix")
    return legacy.rank(a)
