"""Independent recount of all recovery and prospective reporting groups."""

from fractions import Fraction as Q
from collections import defaultdict, Counter
from math import sqrt, log
from itertools import product
import json, gzip
from pathlib import Path
from research.stage44b7 import independent as v
from research.stage44b6 import independent as old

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
            nll=[],
            seconds=[],
            evals=[],
            unknown=0,
            failed=0,
        )
    )
    counts = Counter()
    ids = set()
    for pre, t, p, f in (
        (("recovery" if t in v.LEG else "fresh"), t, p, f)
        for t, p, f in product(
            v.LEG + v.FRESH, ("independent", "common"), ("bounded", "gaussian")
        )
    ):
        for e in v.read(f"{pre}_obs_{t}_{p}_{f}.json.gz")["episodes"]:
            ident = (pre, t, p, f, e["episode"])
            assert ident not in ids
            ids.add(ident)
            counts[pre + "/episodes"] += 1
            for o in e["outputs"]:
                counts[pre + "/acquisitions"] += 1
                idx = o["rows"]
                held = [float(Q(x)) for i, x in enumerate(e["truth"]) if i not in idx]
                truth = int(e["site"] >= 0)
                if pre == "fresh":
                    assert set(o["methods"]) == {
                        "CID",
                        "RM_continuous",
                        "RM_grid",
                        "BMU",
                        "EDMF_sidak",
                        "EDMF_bonferroni",
                        "EDMF_joint",
                    }
                    assert (
                        o["methods"]["RM_continuous"]["objective"]
                        <= o["methods"]["RM_grid"]["objective"] + 1e-8
                    )
                else:
                    assert set(o["methods"]) == {"CID"}
                for k, r in o["methods"].items():
                    counts[pre + "/methods"] += 1
                    for t0, p0 in ((t, p), (t, "all"), ("all", "all")):
                        for tag in {
                            e["stratum"],
                            "outside" if e["stratum"] == "outside" else "in_domain",
                        }:
                            key = "/".join(
                                (pre, t0, p0, f, o["design"], o["shift"], tag, k)
                            )
                            d = sums[key]
                            c = d["c"]
                            c["n"] += 1
                            assert r["issued"] in (None, 0, 1) and r["forced"] in (
                                None,
                                0,
                                1,
                            )
                            c[
                                "reject"
                                if r["rejected"]
                                else "abstain"
                                if r["issued"] is None
                                else "correct"
                                if r["issued"] == truth
                                else "wrong"
                            ] += 1
                            c["true_site"] += e["site"] in r["site_support"]
                            c["true_class"] += any(
                                int(j >= 0) == truth for j in r["site_support"]
                            )
                            c["forced"] += r["forced"] is not None
                            c["forced_correct"] += r["forced"] == truth
                            if k == "CID":
                                E = v.error(t, p, Q(1), idx, f)
                                d["support"].append(
                                    old.inside(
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
                                par = list(map(float, map(Q, e["params"])))
                                d["par"].append(
                                    sum(
                                        abs(a - b) / 2
                                        for a, b in zip(par, r["estimate"][: len(par)])
                                    )
                                    / len(par)
                                )
                            if r["p_damage"] is not None:
                                p0x = r["p_damage"]
                                assert 0 <= p0x <= 1
                                d["prob"].append((p0x - truth) ** 2)
                                d["nll"].append(
                                    -log(max(1e-15, p0x if truth else 1 - p0x))
                                )
                            d["seconds"].append(r["seconds"])
                            d["evals"].append(r["evaluations"])
    s = json.loads((P / "summary.json").read_text())
    assert dict(counts) == s["scope"] and set(sums) == set(s["metrics"])
    from research.stage44b5.verify_maps import wilson

    for k, d in sums.items():
        r = s["metrics"][k]
        c = d["c"]
        n = c["n"]
        issued = c["correct"] + c["wrong"]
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
            ("nll", "nll_capped"),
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
        want = (
            "INSUFFICIENT"
            if n < 40 or issued < 20
            else "MEETS_SCREEN"
            if wilson(c["wrong"], issued)[1] <= 0.10 and wilson(issued, n)[0] >= 0.50
            else "DOES_NOT_MEET_SCREEN"
        )
        assert want == r["selective_screen"]
    out = dict(
        scope=dict(counts),
        rows=len(sums),
        verified="counts, support, predictions, parameter errors, probability metrics, resource counts, screens and RM grid fallback objective",
    )
    (P / "aggregation_audit.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
