"""Independent aggregation of qualification records, no production inference imports."""

from pathlib import Path
from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import sqrt
import gzip, json
from research.stage44b6 import independent as v

P = Path(__file__).resolve().parent


def close(a, b):
    return abs(a - b) <= 1e-10 * (1 + abs(a) + abs(b))


def main():
    sums = defaultdict(
        lambda: dict(
            c=Counter(),
            support=[],
            sq=[],
            hit=[],
            width=[],
            par=[],
            prob=[],
            seconds=[],
            evals=[],
            unknown=0,
            failed=0,
        )
    )
    epids = set()
    acquisitions = 0
    methods = 0
    bias = 0
    for path in sorted(P.glob("episodes_*.json.gz")):
        with gzip.open(path, "rt") as f:
            eps = json.load(f)
        for e in eps:
            t, p, f, j = e["topology"], e["profile"], e["family"], e["site"]
            id = (t, p, f, e["episode"])
            assert id not in epids
            epids.add(id)
            for o in e["outputs"]:
                acquisitions += 1
                bias += o["shift"] != "0"
                idx = o["rows"]
                held = [float(Q(y)) for i, y in enumerate(e["truth"]) if i not in idx]
                truth = int(j >= 0)
                for k, r in o["methods"].items():
                    methods += 1
                    for t0, p0 in ((t, p), (t, "all"), ("all", "all")):
                        for tag in {
                            e["stratum"],
                            "outside" if e["stratum"] == "outside" else "in_domain",
                        }:
                            key = "/".join((t0, p0, f, o["design"], o["shift"], tag, k))
                            d = sums[key]
                            c = d["c"]
                            c["n"] += 1
                            c[
                                "reject"
                                if r["rejected"]
                                else "abstain"
                                if r["issued"] is None
                                else "correct"
                                if r["issued"] == truth
                                else "wrong"
                            ] += 1
                            c["true_site"] += j in r["site_support"]
                            c["true_class"] += any(
                                int(s >= 0) == truth for s in r["site_support"]
                            )
                            c["forced"] += r["forced"] is not None
                            c["forced_correct"] += r["forced"] == truth
                            if k == "CID":
                                E = v.error(t, p, Q(1), idx, f)
                                d["support"].append(
                                    v.inside(
                                        E,
                                        tuple(
                                            Q(e["observed"][i])
                                            + Q(o["shift"])
                                            - Q(e["truth"][i])
                                            for i in idx
                                        ),
                                    )
                                )
                                d["unknown"] += sum(
                                    x["status"] == "UNKNOWN" for x in r["receipts"]
                                )
                                c["unknown_episodes"] += any(
                                    x["status"] == "UNKNOWN" for x in r["receipts"]
                                )
                            d["failed"] += r.get("failed_starts", 0)
                            if held and r["held_point"] is not None:
                                d["sq"].append(
                                    sum(
                                        (y - x) ** 2
                                        for y, x in zip(
                                            held, r["held_point"], strict=True
                                        )
                                    )
                                    / len(held)
                                )
                            if held and r["held_interval"] is not None:
                                d["hit"].append(
                                    all(
                                        a - 1e-12 <= y <= b + 1e-12
                                        for y, (a, b) in zip(
                                            held, r["held_interval"], strict=True
                                        )
                                    )
                                )
                                d["width"].append(
                                    sum(b - a for a, b in r["held_interval"])
                                    / len(held)
                                )
                            if r["estimate"] is not None:
                                p0x = list(map(float, map(Q, e["params"])))
                                d["par"].append(
                                    sum(
                                        abs(a - b) / 2
                                        for a, b in zip(p0x, r["estimate"][: len(p0x)])
                                    )
                                    / len(p0x)
                                )
                            if r["p_damage"] is not None:
                                d["prob"].append((r["p_damage"] - truth) ** 2)
                            d["seconds"].append(r["seconds"])
                            d["evals"].append(r["evaluations"])
    s = json.loads((P / "summary.json").read_text())
    assert (
        (len(epids), acquisitions, bias, methods)
        == (s["episodes"], s["acquisitions"], s["bias_controls"], s["methods"])
        == (96, 208, 16, 1456)
    )
    assert set(sums) == set(s["metrics"])
    for k, d in sums.items():
        r = s["metrics"][k]
        c = d["c"]
        assert all(c[a] == b for a, b in r["counts"].items())
        assert (
            d["unknown"] == r["unknown_receipts"]
            and d["failed"] == r["failed_optimizer_starts"]
        )
        assert (
            sum(d["support"]) == r["true_support_inside"]["numerator"]
            and len(d["support"]) == r["true_support_inside"]["denominator"]
        )
        assert (
            len(d["sq"]) == r["heldout_point_n"]
            and len(d["hit"]) == r["heldout_interval_n"]
            and len(d["par"]) == r["parameter_estimates"]
            and len(d["prob"]) == r["probability_n"]
        )
        assert sum(d["hit"]) == r["heldout_simultaneous_coverage"]["numerator"]
        for key, field in (
            ("sq", "heldout_rmse_mm"),
            ("width", "heldout_mean_width_mm"),
            ("par", "normalized_latent_mae"),
            ("prob", "brier"),
            ("seconds", "mean_seconds"),
            ("evals", "mean_evaluations"),
        ):
            a = d[key]
            expected = (
                (sqrt(sum(a) / len(a)) if key == "sq" else sum(a) / len(a))
                if a
                else None
            )
            assert (expected is None and r[field] is None) or close(expected, r[field])
    out = dict(
        episodes=len(epids),
        acquisitions=acquisitions,
        method_records=methods,
        metric_rows=len(sums),
        scope="decision counts, support validity, unknown receipts, optimizer failures, point and interval availability, prediction RMSE, interval coverage and width, normalized latent MAE, Brier, runtime/evaluation means",
    )
    (P / "aggregation_audit.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
