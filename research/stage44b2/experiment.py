import json, time
from pathlib import Path
from collections import Counter
from research.stage44b2 import model as m
from research.stage44b2.oracle import solve


def main():
    start = time.monotonic()
    records = [
        solve(n, j, r, d)
        for n in (2, 3, 4)
        for r in m.REGIMES
        for j in range(n)
        for d in m.DESIGNS
    ]
    summary = {
        r: {
            d: dict(
                Counter(
                    x["status"]
                    for x in records
                    if x["regime"] == r and x["design"] == d
                )
            )
            for d in m.DESIGNS
        }
        for r in m.REGIMES
    }
    out = dict(
        records=records,
        counts=dict(Counter(x["status"] for x in records)),
        methods=dict(Counter(x["method"] for x in records)),
        by_regime_design=summary,
    )
    path = Path(__file__).resolve().parent
    (path / "receipts.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "records"}, indent=2))
    print("Elapsed seconds:", round(time.monotonic() - start, 3))


if __name__ == "__main__":
    main()
