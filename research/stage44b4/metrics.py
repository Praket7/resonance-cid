"""Summarize paired simulation episodes; never count repeated methods as new trials."""

from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q
from math import sqrt, log
import gzip, json
import numpy as np

P = Path(__file__).resolve().parent
SCALES = np.array([0.0015, 4e-8, 100 / 97 - 100 / 103, 1 / 3])


def load():
    for p in sorted(P.glob("episodes_*.json.gz")):
        with gzip.open(p, "rt") as f:
            yield from json.load(f)


def wilson(k, n):
    if not n:
        return None
    z = 1.959963984540054
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return [0.0 if k == 0 else max(0, c - h), 1.0 if k == n else min(1, c + h)]


def prop(k, n):
    return dict(
        numerator=k, denominator=n, value=k / n if n else None, wilson95=wilson(k, n)
    )


def summarize(rows):
    n = len(rows)
    issued = []
    forced = []
    site = []
    classes = []
    instance = []
    residual = []
    errors = []
    widths = []
    sq = []
    hit = []
    sim = []
    iw = []
    prob = []
    candidates = []
    fractions = []
    secs = []
    ev = []
    rejected = unknowns = unknown_trials = compatible = 0
    support = []
    ood = 0
    for ep, o, key, r in rows:
        truth = int(ep["site"] >= 0)
        site0 = ep["site"]
        if r["issued"] is not None:
            issued.append(int(r["issued"] != truth))
        if r["forced"] is not None:
            forced.append(int(r["forced"] != truth))
        site.append(site0 in r["site_support"])
        classes.append(any(int(j >= 0) == truth for j in r["site_support"]))
        rejected += int(r["rejected"])
        u = r.get("unknown", 0)
        unknowns += u
        unknown_trials += int(u > 0)
        compatible += int(site0 in r.get("compatible", []))
        if r.get("true_instance_retained") is not None:
            instance.append(r["true_instance_retained"])
        if r.get("true_residual_accepted") is not None:
            residual.append(r["true_residual_accepted"])
        if r.get("support_truth_inside") is not None:
            support.append(r["support_truth_inside"])
        a, b, s, z = map(Q, ep["params"])
        par = np.array([a, b, s, z / s], float)
        if r["estimate"] is not None:
            errors.append(np.abs(np.array(r["estimate"]) - par) / SCALES)
        if r["param_width"] is not None:
            widths.append(np.array(r["param_width"]) / SCALES)
        y = np.array(
            [float(Q(t)) for i, t in enumerate(ep["truth"]) if i not in o["rows"]]
        )
        if len(y):
            if r["held_point"] is not None:
                sq.append(float(np.mean((np.array(r["held_point"]) - y) ** 2)))
            if r["held_interval"] is not None:
                bounds = np.array(r["held_interval"])
                ok = (bounds[:, 0] - 1e-12 <= y) & (y <= bounds[:, 1] + 1e-12)
                hit.append(float(ok.mean()))
                sim.append(bool(ok.all()))
                iw.append(float(np.mean(bounds[:, 1] - bounds[:, 0])))
        if r["p_damage"] is not None:
            prob.append((r["p_damage"], truth))
        if r["candidate_count"] is not None:
            candidates.append(r["candidate_count"])
        if r.get("candidate_fraction") is not None:
            fractions.append(r["candidate_fraction"])
        secs.append(r["seconds"])
        ev.append(r["evaluations"])
        ood += ep["stratum"] == "outside"

    def avg(xs):
        return float(np.mean(xs)) if xs else None

    def avgv(xs):
        return np.mean(xs, axis=0).tolist() if xs else None

    trueprob = [p if t else 1 - p for p, t in prob]
    # Finite capped log loss reported with explicit zero true-mass count.
    return dict(
        episodes=n,
        outside=ood,
        coverage=prop(len(issued), n),
        selective_error=prop(sum(issued), len(issued)),
        correct_issued=prop(len(issued) - sum(issued), n),
        forced_coverage=prop(len(forced), n),
        forced_error=prop(sum(forced), len(forced)),
        forced_correct_all=prop(len(forced) - sum(forced), n),
        rejection=prop(rejected, n),
        true_site_retained=prop(sum(site), n),
        true_binary_class_retained=prop(sum(classes), n),
        true_instance_retained=prop(sum(instance), len(instance)),
        true_residual_accepted=prop(sum(residual), len(residual)),
        true_support_inside=prop(sum(support), len(support)),
        cid_compatible_true_site=prop(compatible, n)
        if rows[0][3]["kind"] == "certificate"
        else None,
        unknown_receipts=unknowns,
        unknown_episodes=unknown_trials,
        parameter_estimate_n=len(errors),
        parameter_normalized_mae=avgv(errors),
        parameter_width_n=len(widths),
        parameter_normalized_width=avgv(widths),
        held_point_n=len(sq),
        held_rmse_mm=sqrt(avg(sq)) if sq else None,
        held_interval_n=len(hit),
        held_mean_coordinate_coverage=avg(hit),
        held_simultaneous_coverage=prop(sum(sim), len(sim)),
        held_mean_interval_width_mm=avg(iw),
        probability_n=len(prob),
        brier=avg([(p - t) ** 2 for p, t in prob]),
        nll_capped=avg([-log(max(v, 1e-15)) for v in trueprob]),
        zero_true_posterior=sum(v <= 0 for v in trueprob),
        candidate_count_mean=avg(candidates),
        candidate_fraction_mean=avg(fractions),
        mean_seconds=avg(secs),
        mean_evaluations=avg(ev),
    )


def build(episodes):
    cells = defaultdict(list)
    pool = defaultdict(list)
    for ep in episodes:
        for o in ep["outputs"]:
            for key, r in o["methods"].items():
                row = (ep, o, key, r)
                g = (ep["n"], ep["profile"], ep["family"], o["design"], o["arm"], key)
                cells[g + (ep["stratum"],)].append(row)
                # In-domain aggregate remains within one acquisition, never pool overlapping methods/acquisitions as independent trials.
                if ep["stratum"] != "outside":
                    cells[g + ("in_domain",)].append(row)
                    pool[
                        (ep["family"], o["design"], o["arm"], key, "in_domain")
                    ].append(row)
                else:
                    pool[(ep["family"], o["design"], o["arm"], key, "outside")].append(
                        row
                    )
    return (
        {"/".join(map(str, k)): summarize(v) for k, v in sorted(cells.items())},
        {"/".join(map(str, k)): summarize(v) for k, v in sorted(pool.items())},
    )


def main():
    from research.stage44b4.independent import true_support

    eps = list(load())
    for e in eps:
        for o in e["outputs"]:
            for key, r in o["methods"].items():
                if r["kind"] == "certificate":
                    r["support_truth_inside"] = true_support(
                        e, o, "outer" if key == "CID_outer_box" else o["arm"]
                    )
    cells, pool = build(eps)
    with gzip.GzipFile(
        filename=str(P / "metrics_cells.json.gz"), mode="wb", mtime=0
    ) as f:
        f.write(json.dumps(cells, separators=(",", ":"), allow_nan=False).encode())
    out = dict(
        episodes=len(eps),
        acquisition_instances=sum(len(e["outputs"]) // 2 for e in eps),
        assumption_instances=sum(len(e["outputs"]) for e in eps),
        methods=sum(len(o["methods"]) for e in eps for o in e["outputs"]),
        cells=len(cells),
        pooled=pool,
    )
    (P / "summary.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(
        "Episodes",
        out["episodes"],
        "acquisitions",
        out["acquisition_instances"],
        "method records",
        out["methods"],
        "cells",
        len(cells),
    )
    for k, v in pool.items():
        if "/full/matched/" in k and k.endswith("/in_domain") and not "grid3" in k:
            print(
                k,
                "issued",
                v["coverage"]["value"],
                "risk",
                v["selective_error"]["value"],
                "retained",
                v["true_site_retained"]["value"],
                "reject",
                v["rejection"]["value"],
                "brier",
                v["brier"],
            )


if __name__ == "__main__":
    main()
