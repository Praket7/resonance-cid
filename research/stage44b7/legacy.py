"""B6 adapter; original model and exact uncertainty domain remain frozen."""

from research.stage44b6.model import *


def relative_bound(t, j, box):
    c = tuple((a + b) / 2 for a, b in box)
    r = tuple((b - a) / 2 for a, b in box)
    values = [
        Q(3, 100) * r[0] / (1 + Q(3, 100) * c[0]),
        Q(1, 10) * r[1] / (1 + c[1] / 10),
        Q(1, 10) * r[2] / (1 + c[2] / 10),
    ]
    if j >= 0:
        values.append(
            (Q(3, 100) * r[0] + Q(1, 40) * r[3])
            / (1 + Q(3, 100) * c[0] - Q(9, 40) - c[3] / 40)
        )
    return max(values)
