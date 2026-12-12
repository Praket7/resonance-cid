"""Independent exact FE/support and map audit; imports no production B5 model."""

from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from functools import lru_cache
import gzip, json
from research.stage44b2 import independent as fe
from research.stage44b3 import independent as old

P = Path(__file__).resolve().parent
check = fe.check
PROFILES = ("independent", "common", "calibration")
WIDTHS = tuple(map(Q, ("0", "1/4", "1/2", "1", "2", "4")))
NAMES = ("empty", "tip_F_w", "tip_FM_w", "force_all_w", "force_all", "full")


@lru_cache(None)
def err(n, p, t, mu):
    original = old.profile(n, p)
    return tuple(
        (
            mu,
            tuple(x * t for x in g) if t else (),
            -(hi - lo) * t / 2,
            (hi - lo) * t / 2,
        )
        for c, g, lo, hi in original
    )


def verify(r):
    n, j, p, t, name, mu = (
        r["n"],
        r["site"],
        r["profile"],
        Q(r["width"]),
        r["design"],
        Q(r["bias"]),
    )
    idx = fe.expected_rows(n, name)
    check(tuple(r["rows"]) == idx, "bad rows")
    e = err(n, p, t, mu)
    sel = tuple(e[i] for i in idx)
    status = r["status"]
    if status == "SEPARATED":
        w = tuple(map(Q, r["w"]))
        check(len(w) == len(idx) and any(w), "bad direction")
        if idx:
            lo, hi = old.error_extrema(sel, w)
        else:
            raise ValueError("empty separation")
        a = fe.corner_fe(n, -1, "broad")
        b = fe.corner_fe(n, j, "broad")
        gap = (
            min(fe.dot(tuple(v[i] for i in idx), w) for v in a)
            + lo
            - max(fe.dot(tuple(v[i] for i in idx), w) for v in b)
            - hi
        )
        check(gap > 0 and gap == Q(r["gap"]), "bad gap")
    elif status == "COLLISION":
        h = fe.fe(n, -1, "broad", tuple(map(Q, r["healthy"])))
        d = fe.fe(n, j, "broad", tuple(map(Q, r["damaged"])))
        zh = old.offset(e, tuple(map(Q, r["zh"])))
        zd = old.offset(e, tuple(map(Q, r["zd"])))
        y = tuple(map(Q, r["reading"]))
        check(len(y) == len(idx), "bad witness dimension")
        for i, v in zip(idx, y, strict=True):
            _, _, lo, hi = e[i]
            check(
                lo <= v - h[i] - zh[i] <= hi and lo <= v - d[i] - zd[i] <= hi,
                "invalid witness",
            )
    else:
        check(status == "UNKNOWN" and r["method"] == "unverified", "bad unknown")
    return status


def run(data):
    records = data["records"]
    seen = {}
    for r in records:
        key = (r["n"], r["profile"], r["site"], Q(r["width"]), r["design"])
        check(key not in seen and Q(r["bias"]) == Q(1, 100), "duplicate or wrong bias")
        seen[key] = verify(r)
    expected = {
        (n, p, j, t, d)
        for n, p, t, d in product((2, 3, 4), PROFILES, WIDTHS, NAMES)
        for j in range(n)
    }
    check(set(seen) == expected, "missing sweep")
    nest = 0
    for n, p, t, d in product((2, 3, 4), PROFILES, WIDTHS, NAMES):
        for j in range(n):
            for u in WIDTHS:
                if t < u:
                    check(
                        not (
                            seen[n, p, j, t, d] == "COLLISION"
                            and seen[n, p, j, u, d] == "SEPARATED"
                        ),
                        "error nesting",
                    )
                    nest += 1
            for dd in NAMES:
                if set(fe.expected_rows(n, d)) < set(fe.expected_rows(n, dd)):
                    check(
                        not (
                            seen[n, p, j, t, d] == "SEPARATED"
                            and seen[n, p, j, t, dd] == "COLLISION"
                        ),
                        "projection nesting",
                    )
                    nest += 1
            if p != "independent":
                check(
                    not (
                        seen[n, "independent", j, t, d] == "SEPARATED"
                        and seen[n, p, j, t, d] == "COLLISION"
                    ),
                    "outer marginal contradiction",
                )
                nest += 1
    bkeys = set()
    for r in data["translations"]:
        n, p, j, mu = r["n"], r["profile"], r["site"], Q(r["bias"])
        key = (n, p, j, mu)
        check(
            key not in bkeys
            and mu in (Q(-1, 25), Q(0), Q(1, 25))
            and Q(r["width"]) == 1
            and r["design"] == "full",
            "bad translated case",
        )
        bkeys.add(key)
        s = verify(r)
        check(
            s == seen[n, p, j, Q(1), "full"]
            or "UNKNOWN" in (s, seen[n, p, j, Q(1), "full"]),
            "translation contradiction",
        )
    check(len(bkeys) == 81, "missing translation")
    olddata = json.loads((P.parent / "stage44b3/receipts.json").read_text())
    expected_bounds = [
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
        for d in olddata["designs"]
        if d["profile"] in PROFILES
    ]
    check(data["exact_width1_group_bounds"] == expected_bounds, "bounds changed")
    for x in olddata["benchmark"]:
        if x["profile"] not in PROFILES:
            continue
        check(
            seen[x["n"], x["profile"], x["site"], Q(1), x["design"]]
            == olddata["records"][x["receipt"]]["status"],
            "width1 mismatch",
        )
    ckeys = set()
    for c in data["cells"]:
        n, p, t, d = c["n"], c["profile"], Q(c["width"]), c["design"]
        key = (n, p, t, d)
        check(key not in ckeys, "duplicate cell")
        ckeys.add(key)
        rr = [records[i] for i in c["receipts"]]
        check(
            {r["site"] for r in rr} == set(range(n))
            and len(rr) == n
            and all(
                (r["n"], r["profile"], Q(r["width"]), r["design"]) == key for r in rr
            ),
            "wrong cell receipts",
        )
        s = Counter(r["status"] for r in rr)
        check(
            (c["separated"], c["collision"], c["unknown"])
            == (s["SEPARATED"], s["COLLISION"], s["UNKNOWN"]),
            "bad counts",
        )
        check(
            c["status"]
            == (
                "CERTIFIED"
                if s["SEPARATED"] == n
                else "AMBIGUOUS"
                if s["COLLISION"]
                else "UNRESOLVED"
            ),
            "bad cell status",
        )
        idx = fe.expected_rows(n, d)
        groups = {i // 2 for i in idx}
        check(
            c["groups"] == len(groups)
            and c["readings"] == len(idx)
            and c["whole_group_workload"] == sum(2 + (i >= n + 1) for i in groups),
            "bad costs",
        )

        def nom(site):
            a, b, s, z = ((a + b) / 2 for a, b in fe.limits("broad", site))
            return fe.fe(n, site, "broad", (a, b, s, s * z))

        h = nom(-1)
        scale = [max(Q(1, 100), abs(v)) for v in h]
        sig = [
            max((abs(nom(j)[i] - h[i]) / scale[i] for i in idx), default=Q(0))
            for j in range(n)
        ]
        e = err(n, p, t, Q(1, 100))
        wid = max(
            (
                (hi - lo) / 2 / scale[i]
                for i, (lo, hi) in enumerate(old.marginals(e))
                if i in idx
            ),
            default=Q(0),
        )
        bias = max((Q(1, 100) / scale[i] for i in idx), default=Q(0))
        check(
            (
                Q(c["signal_min"]),
                Q(c["signal_max"]),
                Q(c["relative_width"]),
                Q(c["relative_bias"]),
            )
            == (min(sig), max(sig), wid, bias),
            "bad dimensionless axes",
        )
    check(len(ckeys) == 324, "missing map cells")
    return dict(
        receipts=len(records),
        translations=len(bkeys),
        cells=len(ckeys),
        nesting_checks=nest,
        width1_baseline_checks=162,
        bounds=len(expected_bounds),
        status=dict(Counter(seen.values())),
    )


def main():
    with gzip.open(P / "structural.json.gz", "rt") as f:
        data = json.load(f)
    out = run(data)
    (P / "structural_verification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
