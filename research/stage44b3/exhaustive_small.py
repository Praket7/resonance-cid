"""Post-run exhaustive small catalog control, not an independent qualification cohort."""

from pathlib import Path
import json
from collections import Counter
from research.stage44b3 import beam as b, independent as v

P = Path(__file__).resolve().parent


def replay(out):
    main = json.loads((P / "receipts.json").read_text())
    expected = {(p, m, j) for p in v.PROFILES for m in range(64) for j in (0, 1)}
    seen = {}
    stats = {}
    for item in out:
        p, mask, j = item["profile"], item["mask"], item["site"]
        key = (p, mask, j)
        v.check(key in expected and key not in seen, "unexpected exhaustive query")
        r = item["receipt"]
        v.check(
            (r["n"], r["profile"], r["site"], tuple(r["rows"]))
            == (2, p, j, v.group_rows(2, mask)),
            "query mismatch",
        )
        seen[key] = v.verify(r)
    v.check(set(seen) == expected, "incomplete exhaustive control")
    for p in v.PROFILES:
        feasible = []
        possible = []
        for mask in range(64):
            status = [seen[p, mask, j] for j in (0, 1)]
            if all(x == "SEPARATED" for x in status):
                feasible.append(mask)
            if "COLLISION" not in status:
                possible.append(mask)
        stats[p] = {}
        for obj in ("count", "workload"):
            lo = min((v.cost(2, m, obj) for m in possible), default=None)
            hi = min((v.cost(2, m, obj) for m in feasible), default=None)
            d = next(
                x
                for x in main["designs"]
                if x["n"] == 2 and x["profile"] == p and x["objective"] == obj
            )
            v.check(lo == d["lower"] and hi == d["upper"], "exhaustive bound mismatch")
            stats[p][obj] = [lo, hi]
    return {
        "queries": len(seen),
        "statuses": dict(Counter(seen.values())),
        "objectives_reproduced": 10,
        "bounds": stats,
    }


def main():
    out = []
    for p in b.PROFILES:
        for mask in range(64):
            for j in (0, 1):
                out.append(
                    dict(
                        profile=p,
                        mask=mask,
                        site=j,
                        receipt=b.query(2, j, p, b.group_rows(2, mask)),
                    )
                )
    summary = replay(out)
    (P / "exhaustive_small.json").write_text(
        json.dumps(out, separators=(",", ":")) + "\n"
    )
    (P / "exhaustive_small_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
