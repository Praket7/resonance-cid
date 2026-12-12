from pathlib import Path
from collections import Counter
import json, time
from research.stage44b2 import model as m
from research.stage44b3 import beam as b

P = Path(__file__).resolve().parent


def run():
    start = time.monotonic()
    records = []
    cache = {}
    designs = []

    def ask(n, j, p, idx):
        key = (n, j, p, tuple(idx))
        if key not in cache:
            cache[key] = len(records)
            records.append(b.query(n, j, p, idx))
        return cache[key]

    benchmark = []
    for n in (2, 3, 4):
        for p in b.PROFILES:
            for j in range(n):
                for name in m.DESIGNS:
                    benchmark.append(
                        dict(
                            n=n,
                            site=j,
                            profile=p,
                            design=name,
                            receipt=ask(n, j, p, m.subset(n, name)),
                        )
                    )
    for n in (2, 3, 4):
        for p in b.PROFILES:
            full = (1 << len(b.groups(n))) - 1
            fullids = [ask(n, j, p, b.group_rows(n, full)) for j in range(n)]
            seeds = {
                i
                for i in range(len(records))
                if records[i]["n"] == n
                and records[i]["profile"] == p
                and records[i]["status"] == "COLLISION"
            }
            # All collision cuts are necessary independently of the selected subset.
            cuts = {b.cut(records[i]): i for i in sorted(seeds)}
            for obj in ("count", "workload"):
                attempted = []
                upper = (
                    full
                    if all(records[i]["status"] == "SEPARATED" for i in fullids)
                    else None
                )
                upperids = fullids if upper is not None else []
                masks = sorted(range(full + 1), key=lambda x: (b.cost(n, x, obj), x))
                for _ in range(40):
                    if 0 in cuts:
                        break
                    feasible = [x for x in masks if all(x & c for c in cuts)]
                    if not feasible:
                        break
                    lower = b.cost(n, feasible[0], obj)
                    if upper is not None and lower >= b.cost(n, upper, obj):
                        break
                    candidate = next(
                        (
                            x
                            for x in feasible
                            if x not in attempted
                            and (
                                upper is None
                                or b.cost(n, x, obj) < b.cost(n, upper, obj)
                            )
                        ),
                        None,
                    )
                    if candidate is None:
                        break
                    attempted.append(candidate)
                    ids = []
                    for j in range(n):
                        i = ask(n, j, p, b.group_rows(n, candidate))
                        ids.append(i)
                        if records[i]["status"] == "COLLISION":
                            cuts.setdefault(b.cut(records[i]), i)
                            break
                    if len(ids) == n and all(
                        records[i]["status"] == "SEPARATED" for i in ids
                    ):
                        upper = candidate
                        upperids = ids
                feasible = [x for x in masks if all(x & c for c in cuts)]
                lower = b.cost(n, feasible[0], obj) if feasible else None
                designs.append(
                    dict(
                        n=n,
                        profile=p,
                        objective=obj,
                        cuts=[dict(mask=c, receipt=i) for c, i in sorted(cuts.items())],
                        attempted=attempted,
                        lower=lower,
                        upper=None if upper is None else b.cost(n, upper, obj),
                        upper_mask=upper,
                        upper_receipts=upperids,
                        status="IMPOSSIBLE"
                        if not feasible
                        else "OPTIMAL"
                        if upper is not None and lower == b.cost(n, upper, obj)
                        else "BOUNDED"
                        if upper is not None
                        else "UNKNOWN",
                    )
                )
    out = dict(benchmark=benchmark, records=records, designs=designs)
    (P / "receipts.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
    counts = {
        p: dict(
            Counter(
                records[x["receipt"]]["status"] for x in benchmark if x["profile"] == p
            )
        )
        for p in b.PROFILES
    }
    summary = dict(
        benchmark_counts=counts,
        records=len(records),
        all_statuses=dict(Counter(x["status"] for x in records)),
        design_status=dict(Counter(x["status"] for x in designs)),
        methods=dict(Counter(x["method"] for x in records)),
        designs=[
            {
                k: v
                for k, v in x.items()
                if k not in ("cuts", "attempted", "upper_receipts")
            }
            for x in designs
        ],
    )
    (P / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print("seconds", round(time.monotonic() - start, 3))


if __name__ == "__main__":
    run()
