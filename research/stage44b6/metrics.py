"""Stratified qualification evidence; separate unknown from collision and observed risk."""

from pathlib import Path
from itertools import product
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import sqrt, log
import json, gzip
from research.stage44b6 import independent as v
from research.stage44b4.metrics import prop

P = Path(__file__).resolve().parent


def read(name):
    with gzip.open(P / name, "rt") as f:
        return json.load(f)


def avg(x):
    return sum(x) / len(x) if x else None


def summarize(rows):
    C = Counter()
    sq = []
    coverage = []
    width = []
    pars = []
    probs = []
    seconds = []
    evals = []
    support = []
    unknown = 0
    fail = 0
    for e, o, k, r in rows:
        truth = int(e["site"] >= 0)
        j = e["site"]
        C["n"] += 1
        if r["issued"] is None:
            C["reject" if r["rejected"] else "abstain"] += 1
        else:
            C["correct" if r["issued"] == truth else "wrong"] += 1
        C["true_site"] += j in r["site_support"]
        C["true_class"] += any(int(s >= 0) == truth for s in r["site_support"])
        C["forced"] += r["forced"] is not None
        C["forced_correct"] += r["forced"] == truth
        if k == "CID":
            idx = o["rows"]
            E = v.error(e["topology"], e["profile"], Q(1), idx, e["family"])
            support.append(
                v.inside(
                    E,
                    tuple(
                        Q(e["observed"][i]) + Q(o["shift"]) - Q(e["truth"][i])
                        for i in idx
                    ),
                )
            )
            unknown += r["unknown"]
            C["unknown_episodes"] += r["unknown"] > 0
        fail += r.get("failed_starts", 0)
        held = [float(Q(x)) for i, x in enumerate(e["truth"]) if i not in o["rows"]]
        if held and r["held_point"] is not None:
            sq.append(
                avg([(a - b) ** 2 for a, b in zip(r["held_point"], held, strict=True)])
            )
        if held and r["held_interval"] is not None:
            coverage.append(
                all(
                    lo - 1e-12 <= y <= hi + 1e-12
                    for y, (lo, hi) in zip(held, r["held_interval"], strict=True)
                )
            )
            width.append(avg([hi - lo for lo, hi in r["held_interval"]]))
        if r["estimate"] is not None:
            p = list(map(float, map(Q, e["params"])))
            # compare only coordinates active in true class; normalized latent full width 2
            pars.append(
                avg(
                    [
                        abs(a - b) / 2
                        for a, b in zip(p, r["estimate"][: len(p)], strict=True)
                    ]
                )
            )
        if r["p_damage"] is not None:
            probs.append((r["p_damage"], truth))
        seconds.append(r["seconds"])
        evals.append(r["evaluations"])
    n = C["n"]
    issue = C["correct"] + C["wrong"]
    result = dict(
        counts={
            k: C[k]
            for k in (
                "n",
                "correct",
                "wrong",
                "abstain",
                "reject",
                "true_site",
                "true_class",
                "forced",
                "forced_correct",
                "unknown_episodes",
            )
        },
        coverage=prop(issue, n),
        issued_error=prop(C["wrong"], issue),
        true_support_inside=prop(sum(support), len(support)),
        unknown_receipts=unknown,
        failed_optimizer_starts=fail,
        heldout_point_n=len(sq),
        heldout_rmse_mm=sqrt(avg(sq)) if sq else None,
        heldout_interval_n=len(coverage),
        heldout_simultaneous_coverage=prop(sum(coverage), len(coverage)),
        heldout_mean_width_mm=avg(width),
        normalized_latent_mae=avg(pars),
        parameter_estimates=len(pars),
        probability_n=len(probs),
        brier=avg([(a - b) ** 2 for a, b in probs]),
        nll_capped=avg([-log(max(1e-15, a if b else 1 - a)) for a, b in probs]),
        mean_seconds=avg(seconds),
        mean_evaluations=avg(evals),
    )
    result["selective_screen"] = (
        "INSUFFICIENT"
        if n < 40 or issue < 20
        else "MEETS_SCREEN"
        if result["issued_error"]["wilson95"][1] <= 0.1
        and result["coverage"]["wilson95"][0] >= 0.5
        else "DOES_NOT_MEET_SCREEN"
    )
    return result


def main():
    g = defaultdict(list)
    pair = {}
    total = Counter()
    diagnostic = {}
    for t in ("truss", "frame"):
        d = read(f"pairs_{t}.json.gz")
        rec = d["records"]
        table = {}
        for p, w, name in product(
            ("independent", "common"), ("1/2", "1"), ("sparse", "distributed", "full")
        ):
            rr = [
                rec[x["receipt"]]
                for x in d["benchmark"]
                if (x["profile"], x["width"], x["design"]) == (p, w, name)
            ]
            table["/".join((p, w, name))] = dict(Counter(x["status"] for x in rr))
        pair[t] = dict(
            benchmark=table,
            records=dict(Counter(x["status"] for x in rec)),
            designs=d["designs"],
        )
        # No new optimization: inspect frozen trees and verified root enclosure magnitudes.
        diag = {}
        for j in (-1,) + v.SITES[t]:
            e = v.enclosure(t, j, v.root(t, j))
            diag[str(j)] = (
                None
                if e is None
                else dict(
                    contraction=float(e[3]),
                    max_remainder_mm=float(max(e[2])),
                    min_remainder_mm=float(min(e[2])),
                )
            )
        unk = [r for r in rec if r["status"] == "UNKNOWN"]
        diagnostic[t] = dict(
            root=diag,
            unknown_pair_queries=len(unk),
            unknown_at_node_budget=sum(x["nodes"] == 15 for x in unk),
            unknown_below_budget=sum(x["nodes"] < 15 for x in unk),
            max_nodes=max(x["nodes"] for x in rec),
        )
        for p, f in product(("independent", "common"), ("bounded", "gaussian")):
            for e in read(f"episodes_{t}_{p}_{f}.json.gz"):
                total["episodes"] += 1
                for o in e["outputs"]:
                    total["acquisitions"] += 1
                    total["bias_controls"] += o["shift"] != "0"
                    for k, r in o["methods"].items():
                        total["methods"] += 1
                        domain = "outside" if e["stratum"] == "outside" else "in_domain"
                        for topo, prof in ((t, p), (t, "all"), ("all", "all")):
                            for tag in {domain, e["stratum"]}:
                                g[
                                    (topo, prof, f, o["design"], o["shift"], tag, k)
                                ].append((e, o, k, r))
    result = {"/".join(k): summarize(rows) for k, rows in sorted(g.items())}
    out = dict(
        **total,
        pair=pair,
        diagnostic=diagnostic,
        metric_rows=len(result),
        metrics=result,
    )
    (P / "summary.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("totals", dict(total), "metric rows", len(result))
    print("root diagnostics", json.dumps(diagnostic))
    for t in ("truss", "frame", "all"):
        for f in ("bounded", "gaussian"):
            for k in (
                "CID",
                "RM_continuous",
                "RM_grid",
                "BMU",
                "EDMF_joint",
                "EDMF_bonferroni",
            ):
                x = result[f"{t}/all/{f}/full/0/in_domain/{k}"]
                print(
                    t,
                    f,
                    k,
                    x["counts"],
                    "support",
                    x["true_support_inside"]["numerator"],
                    "unknown",
                    x["unknown_receipts"],
                    "screen",
                    x["selective_screen"],
                )


if __name__ == "__main__":
    main()
