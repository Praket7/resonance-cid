"""Separate exposed recovery and prospective evidence; no pooling them as fresh."""

from pathlib import Path
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import product
import json, gzip
from research.stage44b7 import independent as v
from research.stage44b6 import metrics as baseline
from research.stage44b6 import independent as old

P = Path(__file__).resolve().parent


# Evaluate the same metrics for each topology.
class Errors:
    error = staticmethod(v.error)
    inside = staticmethod(old.inside)


baseline.v = Errors


def main():
    groups = defaultdict(list)
    trans = Counter()
    pairs = {}
    scope = Counter()
    root = {}
    nodes = {}
    for t in v.LEG + v.FRESH:
        pre = "recovery" if t in v.LEG else "fresh"
        d = v.read(f"{pre}_pairs_{t}.json.gz")
        rec = d["records"]
        bc = Counter(rec[b["receipt"]]["status"] for b in d["benchmark"])
        full = Counter(
            rec[b["receipt"]]["status"] for b in d["benchmark"] if b["design"] == "full"
        )
        pairs[t] = dict(
            records=len(rec),
            counts=dict(Counter(r["status"] for r in rec)),
            benchmark=dict(bc),
            full=dict(full),
            designs=d["designs"],
        )
        root[t] = {
            str(j): dict(
                remainder_max_mm=float(max(v.enclosure(t, j, v.root(t, j))[2])),
                rho=float(v.relative(t, j, v.root(t, j))),
            )
            for j in (-1,) + v.SITES[t]
        }
        nodes[t] = dict(
            pair_nodes=sum(r["nodes"] for r in rec),
            max_pair_nodes=max(r["nodes"] for r in rec),
        )
        if pre == "recovery":
            with gzip.open(P.parent / "stage44b6" / f"pairs_{t}.json.gz", "rt") as h:
                prev = json.load(h)
            new = {
                (r["site"], r["profile"], r["width"], tuple(r["rows"])): r for r in rec
            }
            c = Counter()
            for r in prev["records"]:
                k = (r["site"], r["profile"], r["width"], tuple(r["rows"]))
                q = new[k]
                c[r["status"] + "->" + q["status"]] += 1
            assert dict(c) == d["transitions"]
            pairs[t]["transitions"] = dict(c)
        for p, f in product(("independent", "common"), ("bounded", "gaussian")):
            data = v.read(f"{pre}_obs_{t}_{p}_{f}.json.gz")
            eps = data["episodes"]
            old_eps = None
            if pre == "recovery":
                with gzip.open(
                    P.parent / "stage44b6" / f"episodes_{t}_{p}_{f}.json.gz", "rt"
                ) as h:
                    old_eps = json.load(h)
            for i, e in enumerate(eps):
                scope[(pre, "episodes")] += 1
                if old_eps:
                    o = old_eps[i]
                    assert all(e[k] == o[k] for k in e if k != "outputs")
                for n, o in enumerate(e["outputs"]):
                    scope[(pre, "acquisitions")] += 1
                    if old_eps:
                        original = old_eps[i]["outputs"][n]
                        assert all(o[k] == original[k] for k in o if k != "methods")
                        for a, b in zip(
                            original["methods"]["CID"]["receipts"],
                            o["methods"]["CID"]["receipts"],
                        ):
                            assert a["site"] == b["site"]
                            trans[a["status"] + "->" + b["status"]] += 1
                    for k, r in o["methods"].items():
                        scope[(pre, "methods")] += 1
                        domain = "outside" if e["stratum"] == "outside" else "in_domain"
                        for t0, p0 in ((t, p), (t, "all"), ("all", "all")):
                            for tag in {domain, e["stratum"]}:
                                groups[
                                    (pre, t0, p0, f, o["design"], o["shift"], tag, k)
                                ].append((e, o, k, r))
    metrics = {
        "/".join(k): baseline.summarize(rows) for k, rows in sorted(groups.items())
    }
    out = dict(
        scope={"/".join(k): n for k, n in scope.items()},
        pair=pairs,
        recovery_observation_transitions=dict(trans),
        root_enclosures=root,
        resources=nodes,
        metric_rows=len(metrics),
        metrics=metrics,
    )
    (P / "summary.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(
        "scope",
        out["scope"],
        "metric rows",
        len(metrics),
        "recovery transitions",
        dict(trans),
    )
    for pre in ("recovery", "fresh"):
        for f in ("bounded", "gaussian"):
            for name, shift, dom in (
                ("full", "0", "in_domain"),
                ("sparse", "0", "in_domain"),
                ("full", "0", "outside"),
                ("full", "1/50", "in_domain"),
            ):
                print(pre, f, name, shift, dom)
                for k in (
                    "CID",
                    "RM_continuous",
                    "RM_grid",
                    "BMU",
                    "EDMF_sidak",
                    "EDMF_bonferroni",
                    "EDMF_joint",
                ):
                    r = metrics.get(f"{pre}/all/all/{f}/{name}/{shift}/{dom}/{k}")
                    if r:
                        print(
                            k,
                            r["counts"],
                            "unknown",
                            r["unknown_receipts"],
                            "support",
                            r["true_support_inside"]["numerator"],
                            "screen",
                            r["selective_screen"],
                            "held",
                            r["heldout_rmse_mm"],
                            r["heldout_simultaneous_coverage"]["value"],
                            r["heldout_mean_width_mm"],
                        )


if __name__ == "__main__":
    main()
