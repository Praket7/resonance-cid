"""Verify sensitivity scope, original observations, prior-odds invariance and exact bias receipts."""

from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isfinite
import gzip, json
import numpy as np
from research.stage44b4 import independent as v

P = Path(__file__).resolve().parent


def read(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def identity(e):
    return tuple(e[k] for k in ("n", "profile", "family", "episode"))


def close(x, y):
    return abs(x - y) < 1e-10


def verify_probability(r):
    p = r["p_damage"]
    if p is None:
        assert r["rejected"] and r["issued"] is None and r["forced"] is None
        return
    assert 0 <= p <= 1 and not r["rejected"]
    forced = None if abs(p - 0.5) <= 1e-12 else int(p > 0.5)
    issued = forced if max(p, 1 - p) >= 0.95 - 1e-12 else None
    assert r["forced"] == forced and r["issued"] == issued


def tally(rows):
    out = Counter()
    brier = []
    times = []
    ev = []
    for e, r in rows:
        t = int(e["site"] >= 0)
        out["n"] += 1
        if r["issued"] is None:
            out["reject" if r["rejected"] else "abstain"] += 1
        else:
            out["correct" if r["issued"] == t else "wrong"] += 1
        out["retained"] += e["site"] in r["site_support"]
        if r.get("p_damage") is not None:
            brier.append((r["p_damage"] - t) ** 2)
        if "seconds" in r:
            times.append(r["seconds"])
        if "evaluations" in r:
            ev.append(r["evaluations"])
    return dict(
        **{
            k: out[k]
            for k in ("n", "correct", "wrong", "abstain", "reject", "retained")
        },
        probability_n=len(brier),
        brier=float(np.mean(brier)) if brier else None,
        mean_seconds=float(np.mean(times)) if times else None,
        mean_evaluations=float(np.mean(ev)) if ev else None,
    )


def main():
    original = {}
    for p in sorted((P.parent / "stage44b4").glob("episodes_*.json.gz")):
        for e in read(p):
            original[identity(e)] = e
    groups = defaultdict(list)
    prior = {}
    budget = {}
    bias = {}
    cert = Counter()
    bc = 0
    bound = 0
    for n in (2, 3, 4):
        data = read(P / f"sensitivity_{n}.json.gz")
        bc += data["baseline_checks"]
        bound += data["boundary_checks"]
        for r in data["priors"]:
            id = identity(r)
            e = original[id]
            d = r["design"]
            p = r["damage_prior"]
            shape = r["shape"]
            key = id + (d, p, shape)
            assert key not in prior
            prior[key] = r
            assert (
                r["site"] == e["site"]
                and r["stratum"] == e["stratum"]
                and r["evaluations"] == 125 + 625 * n
            )
            verify_probability(r)
            tag = "outside" if r["stratum"] == "outside" else "in_domain"
            groups[("prior", r["family"], d, str(p), shape, tag)].append((r, r))
            groups[
                ("prior_stratum", r["family"], d, str(p), shape, r["stratum"])
            ].append((r, r))
        for r in data["budget"]:
            id = identity(r)
            e = original[id]
            k = r["grid"]
            key = id + (k,)
            assert key not in budget
            budget[key] = r
            assert (
                r["site"] == e["site"]
                and r["stratum"] == e["stratum"]
                and r["evaluations"] == k**3 + n * k**4
            )
            verify_probability(r)
            if k in (3, 5):
                o = next(
                    o
                    for o in e["outputs"]
                    if o["design"] == "full" and o["arm"] == "matched"
                )
                old = o["methods"]["BMU" if k == 5 else "BMU_grid3"]
                assert all(
                    r[a] == old[a]
                    for a in (
                        "issued",
                        "forced",
                        "rejected",
                        "p_damage",
                        "site_support",
                    )
                )
            tag = "outside" if r["stratum"] == "outside" else "in_domain"
            groups[("budget", r["family"], str(k), tag)].append((r, r))
            groups[("budget_stratum", r["family"], str(k), r["stratum"])].append((r, r))
        for r in data["bias"]:
            id = identity(r)
            e = original[id]
            key = id + (r["shift"], r["arm"])
            assert key not in bias
            bias[key] = r
            o = next(
                o
                for o in e["outputs"]
                if o["design"] == "full" and o["arm"] == "matched"
            )
            idx = o["rows"]
            s = Q(r["shift"])
            y = tuple(map(Q, r["observed"]))
            want = tuple(
                Q(e["observed"][i]) + (s if r["arm"] == "unmodeled" else 0) for i in idx
            )
            assert y == want and r["rows"] == idx
            ep = dict(e, observed=r["observed"])
            # Full acquisition rows are the entire original response.
            assert idx == list(range(len(e["truth"])))
            cert.update(v.verify_cid(ep, o, "CID", r["CID"]))
            verify_probability(r["BMU"])
            if r["arm"] == "corrected":
                for method in ("CID", "BMU", "RM_continuous"):
                    old = o["methods"][method]
                    new = r[method]
                    assert all(
                        new[a] == old[a]
                        for a in ("issued", "forced", "rejected", "site_support")
                    )
                    if method == "BMU":
                        assert (
                            new["p_damage"] is None
                            and old["p_damage"] is None
                            or close(new["p_damage"], old["p_damage"])
                        )
            for method in ("CID", "BMU", "RM_continuous"):
                groups[("bias", r["family"], r["shift"], r["arm"], method)].append(
                    (r, r[method])
                )
    assert len(original) == 432 and bc == 864
    assert set(prior) == {
        id + (d, p, s)
        for id in original
        for d, p, s in product(
            ("force_all", "full"), (0.1, 0.5, 0.9), ("uniform", "center")
        )
    }
    chosen = {
        id for id in original if id[-1] in (0, 1, 2, 3, 8, 9, 10, 11, 16, 17, 20, 21)
    }
    assert set(budget) == {id + (k,) for id in chosen for k in (3, 5, 9)}
    assert set(bias) == {
        id + (s, a)
        for id in original
        if id[-1] in (0, 1)
        for s, a in product(("-1/50", "1/50"), ("unmodeled", "corrected"))
    }
    odds = 0
    baseline = 0
    for id in original:
        e = original[id]
        for d in ("force_all", "full"):
            o = next(
                o for o in e["outputs"] if o["design"] == d and o["arm"] == "matched"
            )
            b = prior[id + (d, 0.5, "uniform")]
            old = o["methods"]["BMU"]
            assert all(
                b[k] == old[k] for k in ("issued", "forced", "rejected", "site_support")
            )
            assert (
                b["p_damage"] is None
                and old["p_damage"] is None
                or close(b["p_damage"], old["p_damage"])
            )
            baseline += 1
            for shape in ("uniform", "center"):
                base = prior[id + (d, 0.5, shape)]["p_damage"]
                for mass in (0.1, 0.9):
                    q = prior[id + (d, mass, shape)]["p_damage"]
                    if base is None:
                        assert q is None
                    else:
                        expected = mass * base / (mass * base + (1 - mass) * (1 - base))
                        assert close(q, expected)
                    odds += 1
    data = {"/".join(key): tally(rows) for key, rows in sorted(groups.items())}
    out = dict(
        prior_records=len(prior),
        budget_records=len(budget),
        bias_records=len(bias),
        baseline_checks=baseline,
        prior_odds_checks=odds,
        bias_cid_receipts=dict(cert),
        boundary_checks=bound,
        summary=data,
    )
    (P / "sensitivity_summary.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    print({k: v for k, v in out.items() if k != "summary"})
    for k, r in data.items():
        if (
            (k.startswith("prior/") and "/full/" in k and k.endswith("in_domain"))
            or (k.startswith("budget/") and k.endswith("in_domain"))
            or k.startswith("bias/")
        ):
            print(
                k,
                {
                    a: r[a]
                    for a in (
                        "n",
                        "correct",
                        "wrong",
                        "abstain",
                        "reject",
                        "retained",
                        "mean_evaluations",
                    )
                },
            )


if __name__ == "__main__":
    main()
