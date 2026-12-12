"""Separate recount of prediction and parameter availability, errors, widths, screens."""

from collections import defaultdict
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
import gzip, json
from research.stage44b5.verify_maps import wilson, close

P = Path(__file__).resolve().parent


def read(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def main():
    sums = defaultdict(
        lambda: dict(
            n=0,
            point_n=0,
            param_n=0,
            interval_n=0,
            sim=0,
            width=0.0,
            sq=0.0,
            param=[0.0] * 4,
            coord=0.0,
            brier=0.0,
            prob_n=0,
            seconds=0.0,
            ev=0,
        )
    )
    scale = (0.0015, 4e-8, 100 / 97 - 100 / 103, 1 / 3)
    for p in sorted((P.parent / "stage44b4").glob("episodes_*.json.gz")):
        for e in read(p):
            a, b, s, z = map(Q, e["params"])
            truth = list(map(float, (a, b, s, z / s)))
            for o in e["outputs"]:
                y = [
                    float(Q(v)) for i, v in enumerate(e["truth"]) if i not in o["rows"]
                ]
                for k, r in o["methods"].items():
                    for n, profile in (
                        (str(e["n"]), e["profile"]),
                        ("all", e["profile"]),
                        ("all", "all"),
                    ):
                        for tag in {
                            e["stratum"],
                            "outside" if e["stratum"] == "outside" else "in_domain",
                        }:
                            key = "/".join(
                                (n, profile, e["family"], o["design"], o["arm"], tag, k)
                            )
                            d = sums[key]
                            d["n"] += 1
                            d["seconds"] += r["seconds"]
                            d["ev"] += r["evaluations"]
                            if r["estimate"] is not None:
                                d["param_n"] += 1
                                for j, (u, t, w) in enumerate(
                                    zip(r["estimate"], truth, scale)
                                ):
                                    d["param"][j] += abs(u - t) / w
                            if y and r["held_point"] is not None:
                                assert len(r["held_point"]) == len(y)
                                d["point_n"] += 1
                                d["sq"] += sum(
                                    (u - t) ** 2 for u, t in zip(r["held_point"], y)
                                ) / len(y)
                            if y and r["held_interval"] is not None:
                                assert len(r["held_interval"]) == len(y)
                                d["interval_n"] += 1
                                assert all(l <= h for l, h in r["held_interval"])
                                ok = [
                                    l - 1e-12 <= t <= h + 1e-12
                                    for t, (l, h) in zip(y, r["held_interval"])
                                ]
                                d["sim"] += all(ok)
                                d["coord"] += sum(ok) / len(y)
                                d["width"] += sum(
                                    h - l for l, h in r["held_interval"]
                                ) / len(y)
                            if r["p_damage"] is not None:
                                d["prob_n"] += 1
                                d["brier"] += (r["p_damage"] - int(e["site"] >= 0)) ** 2
    maps = read(P / "maps.json.gz")
    assert set(sums) == set(maps)
    for key, d in sums.items():
        r = maps[key]
        n = d["n"]
        k = d["interval_n"]
        assert (n, d["point_n"], d["param_n"], k, d["prob_n"]) == (
            r["episodes"],
            r["held_point_n"],
            r["parameter_estimate_n"],
            r["held_interval_n"],
            r["probability_n"],
        )
        assert close(d["seconds"] / n, r["mean_seconds"]) and close(
            d["ev"] / n, r["mean_evaluations"]
        )
        if d["point_n"]:
            assert close(sqrt(d["sq"] / d["point_n"]), r["held_rmse_mm"])
        if d["param_n"]:
            assert all(
                close(x / d["param_n"], z)
                for x, z in zip(d["param"], r["parameter_normalized_mae"])
            )
        if d["prob_n"]:
            assert close(d["brier"] / d["prob_n"], r["brier"])
        if k:
            assert d["sim"] == r["held_simultaneous_coverage"]["numerator"]
            assert close(d["coord"] / k, r["held_mean_coordinate_coverage"]) and close(
                d["width"] / k, r["held_mean_interval_width_mm"]
            )
        flag = (
            "NOT_AVAILABLE"
            if not k
            else "INSUFFICIENT"
            if n < 40 or k < 20
            else "MEETS_SCREEN"
            if k / n >= 0.9 and wilson(d["sim"], k)[0] >= 0.8
            else "DOES_NOT_MEET_SCREEN"
        )
        assert r["interval_screen"] == flag
        for kk, field in (
            (d["point_n"], "point_screen"),
            (d["param_n"], "parameter_screen"),
        ):
            want = (
                "NOT_AVAILABLE"
                if not kk
                else "INSUFFICIENT"
                if n < 40
                else "AVAILABLE"
                if kk / n >= 0.9
                else "LOW_AVAILABILITY"
            )
            assert r[field] == want
    out = dict(
        rows=len(maps),
        verified=[
            "parameter MAE",
            "prediction RMSE",
            "simultaneous and coordinate coverage",
            "interval width",
            "Brier and denominator",
            "runtime and evaluation counts",
            "availability and interval screens",
        ],
    )
    (P / "prediction_verification.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main()
