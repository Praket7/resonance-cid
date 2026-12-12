"""Frozen width sweep, exact directional and collision receipts."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json, gzip
from research.stage44b2 import model as m
from research.stage44b3 import beam
from research.stage44b3.joint import Error, Image, solve

P = Path(__file__).resolve().parent
PROFILES = ("independent", "common", "calibration")
WIDTHS = tuple(map(Q, ("0", "1/4", "1/2", "1", "2", "4")))
BIASES = tuple(map(Q, ("-1/25", "0", "1/25")))


@lru_cache(None)
def err(n, p, t, mu=Q(1, 100)):
    e = beam.error(n, p)
    return Error(
        (mu,) * len(e.center),
        tuple(tuple(x * t for x in v) for v in e.columns if any(v) and t),
        tuple((-(b - a) * t / 2, (b - a) * t / 2) for a, b in e.residual),
    )


def query(n, p, j, t, name, mu=Q(1, 100)):
    idx = m.subset(n, name)
    e = err(n, p, t, mu).project(idx)

    def im(site):
        return Image(
            tuple(
                tuple(v[i] for i in idx) for v in m.vertex_responses(n, site, "broad")
            ),
            m.vertices(n, site, "broad"),
            e,
        )

    return dict(
        n=n,
        profile=p,
        site=j,
        width=str(t),
        design=name,
        bias=str(mu),
        rows=list(idx),
        **solve(im(-1), im(j)),
    )


def signals(n, p, t, name, mu=Q(1, 100)):
    idx = m.subset(n, name)
    e = err(n, p, t, mu)

    def nom(j):
        a, b, s, d = ((a + b) / 2 for a, b in m.domain(n, j, "broad"))
        return m.response(n, j, "broad", (a, b, s, s * d))

    h = nom(-1)
    scale = [max(Q(1, 100), abs(x)) for x in h]
    signal = [
        max(
            (abs(x - h[i]) / scale[i] for i, x in enumerate(nom(j)) if i in idx),
            default=Q(0),
        )
        for j in range(n)
    ]
    width = max(
        ((e.margins()[i][1] - e.margins()[i][0]) / (2 * scale[i]) for i in idx),
        default=Q(0),
    )
    bias = max((abs(mu) / scale[i] for i in idx), default=Q(0))
    g = {i // 2 for i in idx}
    return dict(
        signal_min=str(min(signal)),
        signal_max=str(max(signal)),
        relative_width=str(width),
        relative_bias=str(bias),
        groups=len(g),
        whole_group_workload=sum(2 + (i >= n + 1) for i in g),
        readings=len(idx),
    )


def main():
    records = []
    cells = []
    translations = []
    for n, p, t, name in product((2, 3, 4), PROFILES, WIDTHS, m.DESIGNS):
        start = len(records)
        rr = [query(n, p, j, t, name) for j in range(n)]
        records.extend(rr)
        c = Counter(r["status"] for r in rr)
        cells.append(
            dict(
                n=n,
                profile=p,
                width=str(t),
                design=name,
                receipts=list(range(start, len(records))),
                separated=c["SEPARATED"],
                collision=c["COLLISION"],
                unknown=c["UNKNOWN"],
                status="CERTIFIED"
                if c["SEPARATED"] == n
                else "AMBIGUOUS"
                if c["COLLISION"]
                else "UNRESOLVED",
                **signals(n, p, t, name),
            )
        )
    for n, p, mu in product((2, 3, 4), PROFILES, BIASES):
        translations.extend(query(n, p, j, Q(1), "full", mu) for j in range(n))
    src = json.loads((P.parent / "stage44b3/receipts.json").read_text())
    bounds = [
        {
            k: d[k]
            for k in (
                "n",
                "profile",
                "objective",
                "lower",
                "upper",
                "upper_mask",
                "status",
            )
        }
        for d in src["designs"]
        if d["profile"] in PROFILES
    ]
    data = dict(
        records=records,
        translations=translations,
        cells=cells,
        exact_width1_group_bounds=bounds,
    )
    with gzip.GzipFile(filename=str(P / "structural.json.gz"), mode="wb", mtime=0) as f:
        f.write(json.dumps(data, separators=(",", ":")).encode())
    out = dict(
        queries=len(records),
        translations=len(translations),
        cells=len(cells),
        statuses=dict(Counter(r["status"] for r in records)),
        cell_status=dict(Counter(r["status"] for r in cells)),
        bounds=len(bounds),
    )
    (P / "structural_summary.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
