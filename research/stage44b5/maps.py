"""Goal-specific retrospective evidence maps, with paired stratified bootstrap."""

from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import gzip, json
import numpy as np
from research.stage44b4 import metrics as m
from research.stage44b4.independent import true_support

P = Path(__file__).resolve().parent
REF = (
    "RM_continuous",
    "RM_grid",
    "BMU",
    "BMU_bias_prior",
    "EDMF_sidak",
    "EDMF_bonferroni",
    "EDMF_joint",
    "CID_outer_box",
)
POINTS = (
    "RM_continuous",
    "RM_grid",
    "BMU",
    "BMU_bias_prior",
    "EDMF_sidak",
    "EDMF_bonferroni",
    "EDMF_joint",
)


def selective(s):
    n = s["episodes"]
    issued = s["coverage"]["numerator"]
    if n < 40 or issued < 20:
        return "INSUFFICIENT"
    return (
        "MEETS_SCREEN"
        if s["selective_error"]["wilson95"][1] <= 0.10
        and s["coverage"]["wilson95"][0] >= 0.50
        else "DOES_NOT_MEET_SCREEN"
    )


def interval(s):
    n = s["episodes"]
    k = s["held_interval_n"]
    if not k:
        return "NOT_AVAILABLE"
    if n < 40 or k < 20:
        return "INSUFFICIENT"
    return (
        "MEETS_SCREEN"
        if k / n >= 0.9 and s["held_simultaneous_coverage"]["wilson95"][0] >= 0.8
        else "DOES_NOT_MEET_SCREEN"
    )


def points(s, key):
    k = s[key + "_n"] if key == "held_point" else s["parameter_estimate_n"]
    n = s["episodes"]
    return (
        "NOT_AVAILABLE"
        if not k
        else "INSUFFICIENT"
        if n < 40
        else "AVAILABLE"
        if k / n >= 0.9
        else "LOW_AVAILABILITY"
    )


def load():
    eps = list(m.load())
    for ep in eps:
        for o in ep["outputs"]:
            for key, r in o["methods"].items():
                if r["kind"] == "certificate":
                    r["support_truth_inside"] = true_support(
                        ep, o, "outer" if key == "CID_outer_box" else o["arm"]
                    )
    return eps


def groups(eps):
    g = defaultdict(list)
    for e in eps:
        domain = "outside" if e["stratum"] == "outside" else "in_domain"
        for o in e["outputs"]:
            for n, p in (
                (str(e["n"]), e["profile"]),
                ("all", e["profile"]),
                ("all", "all"),
            ):
                tags = {domain, e["stratum"]}
                for tag in tags:
                    key = (n, p, e["family"], o["design"], o["arm"], tag)
                    g[key].append((e, o))
    return g


def summaries(g):
    out = {}
    for key, rows in sorted(g.items()):
        methods = sorted(set.intersection(*(set(o["methods"]) for e, o in rows)))
        for k in methods:
            r = m.summarize([(e, o, k, o["methods"][k]) for e, o in rows])
            issue = r["coverage"]["numerator"]
            reject = r["rejection"]["numerator"]
            correct = r["correct_issued"]["numerator"]
            wrong = r["selective_error"]["numerator"]
            assert issue == correct + wrong and reject + issue <= r["episodes"]
            row = dict(
                **r,
                decision_counts=dict(
                    correct=correct,
                    wrong=wrong,
                    abstain=r["episodes"] - issue - reject,
                    reject=reject,
                ),
                selective_screen=selective(r),
                interval_screen=interval(r),
                point_screen=points(r, "held_point"),
                parameter_screen=points(r, "parameter"),
                deterministic_scope=(
                    "CONDITIONAL_ON_ADMITTED_CLASS_AND_SUPPORT"
                    if key[2] == "bounded"
                    and key[-1] != "outside"
                    and key[4] == "matched"
                    and k in ("CID", "CID_outer_box")
                    else "NO_FULL_SUPPORT_GUARANTEE"
                ),
                physical_validity="UNVERIFIED_SYNTHETIC",
            )
            out["/".join(key + (k,))] = row
    return out


def bootstrap(rows, metric, ref, alt, rng):
    # All differences alt minus ref, paired on common availability.
    vals = []
    strata = defaultdict(list)
    for e, o in rows:
        a = o["methods"][alt]
        b = o["methods"][ref]
        t = int(e["site"] >= 0)
        if metric == "correct":
            v = int(a["issued"] == t) - int(b["issued"] == t)
        elif metric == "wrong":
            v = int(a["issued"] is not None and a["issued"] != t) - int(
                b["issued"] is not None and b["issued"] != t
            )
        elif metric == "brier":
            if a["p_damage"] is None or b["p_damage"] is None:
                continue
            v = (a["p_damage"] - t) ** 2 - (b["p_damage"] - t) ** 2
        elif metric == "parameter_mae":
            if a["estimate"] is None or b["estimate"] is None:
                continue
            p, q, s, z = map(Q, e["params"])
            truth = np.array([p, q, s, z / s], float)
            v = float(
                np.mean(
                    (
                        np.abs(np.array(a["estimate"]) - truth)
                        - np.abs(np.array(b["estimate"]) - truth)
                    )
                    / m.SCALES
                )
            )
        elif metric == "held_mse":
            y = np.array(
                [float(Q(t)) for i, t in enumerate(e["truth"]) if i not in o["rows"]]
            )
            if not len(y) or a["held_point"] is None or b["held_point"] is None:
                continue
            v = float(
                np.mean(
                    (np.array(a["held_point"]) - y) ** 2
                    - (np.array(b["held_point"]) - y) ** 2
                )
            )
        elif metric in ("interval_hit", "interval_width"):
            y = np.array(
                [float(Q(t)) for i, t in enumerate(e["truth"]) if i not in o["rows"]]
            )
            if not len(y) or a["held_interval"] is None or b["held_interval"] is None:
                continue
            A = np.array(a["held_interval"])
            B = np.array(b["held_interval"])
            if metric == "interval_width":
                v = float(np.mean(A[:, 1] - A[:, 0]) - np.mean(B[:, 1] - B[:, 0]))
            else:
                v = int(np.all((A[:, 0] - 1e-12 <= y) & (y <= A[:, 1] + 1e-12))) - int(
                    np.all((B[:, 0] - 1e-12 <= y) & (y <= B[:, 1] + 1e-12))
                )
        else:
            raise ValueError("bad metric")
        strata[(e["n"], e["profile"], e["stratum"], t)].append(v)
        vals.append(v)
    n = len(vals)
    if not n:
        return dict(
            n=0,
            total=len(rows),
            difference=None,
            interval95=None,
            interpretation="NOT_AVAILABLE",
        )
    draws = np.zeros(400)
    for v in strata.values():
        z = np.array(v, float)
        draws += z[rng.integers(len(z), size=(400, len(z)))].sum(axis=1)
    lo, hi = np.quantile(draws / n, [0.025, 0.975])
    delta = float(np.mean(vals))
    sufficient = n >= 40 and (metric in ("correct", "wrong") or n / len(rows) >= 0.9)
    return dict(
        n=n,
        total=len(rows),
        difference=delta,
        interval95=[float(lo), float(hi)],
        interpretation="INSUFFICIENT"
        if not sufficient
        else "NO_CLEAR_DIFFERENCE"
        if lo <= 0 <= hi
        else "ALT_HIGHER"
        if lo > 0
        else "ALT_LOWER",
    )


def comparisons(g):
    rng = np.random.default_rng(44505)
    out = []
    for key, rows in sorted(g.items()):
        # Show size-pooled maps, profile-specific and all profiles; avoid meaningless tiny subgroup tests.
        if key[0] != "all" or key[-1] not in ("in_domain", "outside"):
            continue
        avail = set.intersection(*(set(o["methods"]) for e, o in rows))
        for ref in REF:
            if ref not in avail:
                continue
            for metric in ("correct", "wrong", "interval_hit", "interval_width"):
                out.append(
                    dict(
                        cell="/".join(key),
                        ref=ref,
                        alt="CID",
                        metric=metric,
                        **bootstrap(rows, metric, ref, "CID", rng),
                    )
                )
        for alt in POINTS[1:]:
            if alt not in avail:
                continue
            for metric in ("parameter_mae", "held_mse"):
                out.append(
                    dict(
                        cell="/".join(key),
                        ref="RM_continuous",
                        alt=alt,
                        metric=metric,
                        **bootstrap(rows, metric, "RM_continuous", alt, rng),
                    )
                )
        for alt in ("BMU_bias_prior", "BMU_grid3"):
            if alt in avail:
                out.append(
                    dict(
                        cell="/".join(key),
                        ref="BMU",
                        alt=alt,
                        metric="brier",
                        **bootstrap(rows, "brier", "BMU", alt, rng),
                    )
                )
    return out


def main():
    eps = load()
    g = groups(eps)
    maps = summaries(g)
    pairs = comparisons(g)
    for name, val in (("maps", maps), ("paired", pairs)):
        with gzip.GzipFile(
            filename=str(P / (name + ".json.gz")), mode="wb", mtime=0
        ) as f:
            f.write(json.dumps(val, separators=(",", ":"), allow_nan=False).encode())
    from collections import Counter

    out = dict(
        episodes=len(eps),
        groups=len(g),
        metric_rows=len(maps),
        paired_comparisons=len(pairs),
        selective_flags=dict(Counter(x["selective_screen"] for x in maps.values())),
        interval_flags=dict(Counter(x["interval_screen"] for x in maps.values())),
        pair_flags=dict(Counter(x["interpretation"] for x in pairs)),
    )
    (P / "map_summary.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
