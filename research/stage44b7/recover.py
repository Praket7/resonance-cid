"""B6 exposed-case development replay; no original evidence modified."""

from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from time import perf_counter
import gzip, json, sys
from research.stage44b7 import legacy as m, engine
from research.stage44b6 import experiment as old

P = Path(__file__).resolve().parent


def read(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def save(name, obj):
    with gzip.GzipFile(filename=str(P / name) + ".tmp", mode="wb", mtime=0) as f:
        f.write(json.dumps(obj, separators=(",", ":"), allow_nan=False).encode())
    Path(str(P / name) + ".tmp").replace(P / name)


def compare(t):
    E = engine.Engine(m)
    data = read(P.parent / "stage44b6" / f"pairs_{t}.json.gz")
    rec = []
    cache = {}
    changes = Counter()

    def ask(j, p, w, idx):
        key = (j, p, w, tuple(idx))
        if key not in cache:
            e = m.error(t, p, w).project(idx)
            start = perf_counter()
            r = E.decide(t, -1, j, idx, e, e)
            cache[key] = len(rec)
            rec.append(
                dict(
                    site=j,
                    profile=p,
                    width=str(w),
                    rows=list(idx),
                    seconds=perf_counter() - start,
                    **r,
                )
            )
        return cache[key]

    for r in data["records"]:
        i = ask(r["site"], r["profile"], Q(r["width"]), r["rows"])
        a = rec[i]
        changes[r["status"] + "->" + a["status"]] += 1
        assert not (
            r["status"] != "UNKNOWN"
            and a["status"] != "UNKNOWN"
            and r["status"] != a["status"]
        )
    bench = [
        dict(
            **{k: v for k, v in b.items() if k != "receipt"},
            receipt=ask(
                b["site"], b["profile"], Q(b["width"]), m.subset(t, b["design"])
            ),
        )
        for b in data["benchmark"]
    ]
    print(t, "archived", len(rec), dict(changes), flush=True)
    designs = []
    for p in m.PROFILES:
        cuts = {
            old.cut(t, r): i
            for i, r in enumerate(rec)
            if r["profile"] == p and r["width"] == "1" and r["status"] == "COLLISION"
        }
        ids = [ask(j, p, Q(1), m.maskrows(t, 255)) for j in m.SITES[t]]
        for obj in ("count", "workload"):
            upper = 255 if all(rec[i]["status"] == "SEPARATED" for i in ids) else None
            uid = ids if upper is not None else []
            tried = []
            masks = sorted(range(256), key=lambda x: (m.cost(x, obj), x))
            for _ in range(256):
                possible = [v for v in masks if all(v & c for c in cuts)]
                if not possible:
                    break
                cand = next(
                    (
                        v
                        for v in possible
                        if v not in tried
                        and (upper is None or m.cost(v, obj) < m.cost(upper, obj))
                    ),
                    None,
                )
                if cand is None:
                    break
                tried.append(cand)
                rr = []
                for j in m.SITES[t]:
                    i = ask(j, p, Q(1), m.maskrows(t, cand))
                    rr.append(i)
                    if rec[i]["status"] == "COLLISION":
                        cuts.setdefault(old.cut(t, rec[i]), i)
                        break
                if len(rr) == 3 and all(rec[i]["status"] == "SEPARATED" for i in rr):
                    upper = cand
                    uid = rr
            possible = [v for v in masks if all(v & c for c in cuts)]
            lo = m.cost(possible[0], obj) if possible else None
            hi = m.cost(upper, obj) if upper is not None else None
            designs.append(
                dict(
                    profile=p,
                    objective=obj,
                    cuts=[dict(mask=c, receipt=i) for c, i in sorted(cuts.items())],
                    attempted=tried,
                    lower=lo,
                    upper=hi,
                    upper_mask=upper,
                    upper_receipts=uid,
                    status="IMPOSSIBLE"
                    if not possible
                    else "OPTIMAL"
                    if hi is not None and hi == lo
                    else "BOUNDED"
                    if hi is not None
                    else "UNKNOWN",
                )
            )
            print(t, p, obj, lo, hi, designs[-1]["status"], len(tried), flush=True)
    save(
        f"recovery_pairs_{t}.json.gz",
        dict(
            topology=t,
            records=rec,
            benchmark=bench,
            designs=designs,
            transitions=dict(changes),
            archived_count=len(data["records"]),
        ),
    )


def classify(E, t, p, f, idx, y):
    start = perf_counter()
    e = old.support(t, p, f, idx)
    records = [
        dict(site=j, **E.decide(t, j, None, idx, e, y=y)) for j in (-1,) + m.SITES[t]
    ]
    poss = [r["site"] for r in records if r["status"] != "SEPARATED"]
    compat = [r["site"] for r in records if r["status"] == "COLLISION"]
    labels = {int(j >= 0) for j in poss}
    issue = next(iter(labels)) if compat and len(labels) == 1 else None
    held = [i for i in m.subset(t, "full") if i not in idx]
    interval = None
    if poss:
        en = [E.enclosure(t, j, m.root(t, j))[:3] for j in poss]
        interval = [
            [
                float(min(c[i] - sum(abs(g[i]) for g in G) - r[i] for c, G, r in en)),
                float(max(c[i] + sum(abs(g[i]) for g in G) + r[i] for c, G, r in en)),
            ]
            for i in held
        ]
    return dict(
        issued=issue,
        forced=issue,
        rejected=not poss,
        site_support=poss,
        compatible=compat,
        estimate=None,
        held_point=None,
        held_interval=interval,
        param_width=None,
        candidate_count=None,
        p_damage=None,
        seconds=perf_counter() - start,
        evaluations=len(records),
        kind="certificate",
        unknown=sum(r["status"] == "UNKNOWN" for r in records),
        receipts=records,
    )


def observations(t, p, f):
    E = engine.Engine(m)
    eps = read(P.parent / "stage44b6" / f"episodes_{t}_{p}_{f}.json.gz")
    changes = Counter()
    out = []
    for ep in eps:
        oo = []
        for o in ep["outputs"]:
            idx = tuple(o["rows"])
            y = tuple(Q(ep["observed"][i]) + Q(o["shift"]) for i in idx)
            r = classify(E, t, p, f, idx, y)
            for a, b in zip(o["methods"]["CID"]["receipts"], r["receipts"]):
                changes[a["status"] + "->" + b["status"]] += 1
                assert not (
                    a["status"] != "UNKNOWN"
                    and b["status"] != "UNKNOWN"
                    and a["status"] != b["status"]
                )
            oo.append(
                dict(
                    design=o["design"],
                    shift=o["shift"],
                    rows=list(idx),
                    methods={"CID": r},
                )
            )
        out.append(dict(**{k: v for k, v in ep.items() if k != "outputs"}, outputs=oo))
    save(
        f"recovery_obs_{t}_{p}_{f}.json.gz",
        dict(episodes=out, transitions=dict(changes)),
    )
    print(t, p, f, dict(changes), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "pairs":
        compare(sys.argv[2])
    else:
        observations(*sys.argv[2:])
