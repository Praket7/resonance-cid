"""Independent replay of key map counts, screens and paired point differences."""

from pathlib import Path
from collections import Counter, defaultdict
from math import sqrt
from fractions import Fraction as Q
import gzip, json
import numpy as np
from research.stage44b4.independent import true_support

P = Path(__file__).resolve().parent


def read(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def close(a, b):
    return abs(a - b) <= 1e-10 * (1 + abs(a) + abs(b))


def wilson(k, n):
    if not n:
        return None
    z = 1.959963984540054
    den = n + z * z
    center = (k + z * z / 2) / den
    rad = z * sqrt(k * (n - k) / n + z * z / 4) / den
    return (
        0 if k == 0 else max(0, center - rad),
        1 if k == n else min(1, center + rad),
    )


def main():
    g = defaultdict(list)
    truth = {}
    for p in sorted((P.parent / "stage44b4").glob("episodes_*.json.gz")):
        for e in read(p):
            eid = (e["n"], e["profile"], e["family"], e["episode"])
            assert eid not in truth
            truth[eid] = e
            for o in e["outputs"]:
                for size, profile in (
                    (str(e["n"]), e["profile"]),
                    ("all", e["profile"]),
                    ("all", "all"),
                ):
                    for tag in {
                        e["stratum"],
                        "outside" if e["stratum"] == "outside" else "in_domain",
                    }:
                        key = "/".join(
                            (size, profile, e["family"], o["design"], o["arm"], tag)
                        )
                        g[key].append((e, o))
    maps = read(P / "maps.json.gz")
    pairs = read(P / "paired.json.gz")
    expected = set()
    checks = 0
    for key, rows in g.items():
        names = set(rows[0][1]["methods"])
        for e, o in rows:
            names &= set(o["methods"])
        for method in names:
            k = key + "/" + method
            expected.add(k)
            r = maps[k]
            n = len(rows)
            C = Counter()
            inside = []
            for e, o in rows:
                d = o["methods"][method]
                t = int(e["site"] >= 0)
                if d["issued"] is None:
                    C["reject" if d["rejected"] else "abstain"] += 1
                else:
                    C["correct" if d["issued"] == t else "wrong"] += 1
                C["site"] += e["site"] in d["site_support"]
                if d["kind"] == "certificate":
                    inside.append(
                        true_support(
                            e, o, "outer" if method == "CID_outer_box" else o["arm"]
                        )
                    )
                C["unknown"] += d.get("unknown", 0)
            issued = C["correct"] + C["wrong"]
            assert r["episodes"] == n and r["decision_counts"] == {
                x: C[x] for x in ("correct", "wrong", "abstain", "reject")
            }
            assert (
                r["true_site_retained"]["numerator"] == C["site"]
                and r["unknown_receipts"] == C["unknown"]
            )
            assert r["true_support_inside"]["numerator"] == sum(inside) and r[
                "true_support_inside"
            ]["denominator"] == len(inside)
            want = (
                "INSUFFICIENT"
                if n < 40 or issued < 20
                else "MEETS_SCREEN"
                if wilson(C["wrong"], issued)[1] <= 0.1 and wilson(issued, n)[0] >= 0.5
                else "DOES_NOT_MEET_SCREEN"
            )
            assert r["selective_screen"] == want
            for f, a, b in (
                ("coverage", issued, n),
                ("selective_error", C["wrong"], issued),
                ("correct_issued", C["correct"], n),
            ):
                v = r[f]
                assert v["numerator"] == a and v["denominator"] == b
                if b:
                    assert close(v["value"], a / b) and all(
                        close(x, y) for x, y in zip(v["wilson95"], wilson(a, b))
                    )
            checks += 1
    assert set(maps) == expected
    # Independent paired differences; bootstrap bounds are descriptive, not formal population CIs.
    seen = set()
    for r in pairs:
        key = (r["cell"], r["ref"], r["alt"], r["metric"])
        assert key not in seen
        seen.add(key)
        vals = []
        rows = g[r["cell"]]
        for e, o in rows:
            a = o["methods"][r["alt"]]
            b = o["methods"][r["ref"]]
            t = int(e["site"] >= 0)
            kind = r["metric"]
            if kind == "correct":
                v = (a["issued"] == t) - (b["issued"] == t)
            elif kind == "wrong":
                v = (a["issued"] is not None and a["issued"] != t) - (
                    b["issued"] is not None and b["issued"] != t
                )
            elif kind == "brier":
                if None in (a["p_damage"], b["p_damage"]):
                    continue
                v = (a["p_damage"] - t) ** 2 - (b["p_damage"] - t) ** 2
            elif kind == "parameter_mae":
                if a["estimate"] is None or b["estimate"] is None:
                    continue
                p, q, s, z = map(Q, e["params"])
                truthp = list(map(float, (p, q, s, z / s)))
                scale = (0.0015, 4e-8, 100 / 97 - 100 / 103, 1 / 3)
                v = (
                    sum(
                        (abs(x - h) - abs(y - h)) / s
                        for x, y, h, s in zip(
                            a["estimate"], b["estimate"], truthp, scale
                        )
                    )
                    / 4
                )
            else:
                y = [
                    float(Q(t)) for i, t in enumerate(e["truth"]) if i not in o["rows"]
                ]
                if not y:
                    continue
                if kind == "held_mse":
                    if a["held_point"] is None or b["held_point"] is None:
                        continue
                    v = sum(
                        (x - t) ** 2 - (z - t) ** 2
                        for x, z, t in zip(a["held_point"], b["held_point"], y)
                    ) / len(y)
                elif kind == "interval_width":
                    if a["held_interval"] is None or b["held_interval"] is None:
                        continue
                    v = sum(
                        (h - l) - (H - L)
                        for (l, h), (L, H) in zip(
                            a["held_interval"], b["held_interval"]
                        )
                    ) / len(y)
                elif kind == "interval_hit":
                    if a["held_interval"] is None or b["held_interval"] is None:
                        continue
                    v = int(
                        all(
                            l - 1e-12 <= x <= h + 1e-12
                            for x, (l, h) in zip(y, a["held_interval"])
                        )
                    ) - int(
                        all(
                            l - 1e-12 <= x <= h + 1e-12
                            for x, (l, h) in zip(y, b["held_interval"])
                        )
                    )
                else:
                    raise ValueError(kind)
            vals.append(v)
        assert r["n"] == len(vals) and r["total"] == len(rows)
        if vals:
            assert close(r["difference"], sum(vals) / len(vals))
            lo, hi = r["interval95"]
            assert (
                lo <= hi
                and min(vals) - 1e-10 <= lo <= max(vals) + 1e-10
                and min(vals) - 1e-10 <= hi <= max(vals) + 1e-10
            )
            sufficient = len(vals) >= 40 and (
                r["metric"] in ("correct", "wrong") or len(vals) / len(rows) >= 0.9
            )
            flag = (
                "INSUFFICIENT"
                if not sufficient
                else "NO_CLEAR_DIFFERENCE"
                if lo <= 0 <= hi
                else "ALT_HIGHER"
                if lo > 0
                else "ALT_LOWER"
            )
            assert r["interpretation"] == flag
        else:
            assert (
                r["difference"] is None
                and r["interval95"] is None
                and r["interpretation"] == "NOT_AVAILABLE"
            )
    out = dict(
        episodes=len(truth),
        metric_rows=checks,
        paired_point_differences=len(seen),
        scope="decision counts, support validity, Wilson bounds, selective screens, paired estimates and interval range/flags; not independent bootstrap resampling",
    )
    (P / "map_verification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
