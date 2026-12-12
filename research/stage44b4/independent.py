"""Independent FE truth and exact membership receipt checks; no production CID import."""

from pathlib import Path
from fractions import Fraction as Q
from math import ceil, sqrt
from itertools import product
from functools import lru_cache
from collections import Counter
import json, gzip
import numpy as np
from scipy.stats import norm
from research.stage44b2 import independent as fe
from research.stage44b3 import independent as old

P = Path(__file__).resolve().parent
PROFILES = ("independent", "common", "calibration")
LAWS = ("bounded", "gaussian")
DESIGNS = ("tip_FM_w", "force_all", "full")
check = fe.check


def readq(x):
    return tuple(map(Q, x))


@lru_cache(None)
def error_rows(n, p, family, arm, idx):
    rows = tuple(old.profile(n, p)[i] for i in idx)
    k = len(rows)
    if family == "bounded":
        if arm == "matched":
            return rows
        intervals = old.marginals(rows)
        if arm == "outer":
            return tuple((Q(0), (), lo, hi) for lo, hi in intervals)
        if arm == "naive":
            return tuple(
                (Q(0), (), -(hi - lo) / 2, (hi - lo) / 2) for lo, hi in intervals
            )
    check(
        family == "gaussian" and arm in ("matched", "naive"), "invalid error contract"
    )
    active = (
        [j for j in range(len(rows[0][1])) if any(r[1][j] for r in rows)]
        if arm == "matched"
        else []
    )
    t = norm.isf(0.05 / (2 * (k + len(active)))) / sqrt(3)
    factor = Q(ceil(float(t) * 10**12), 10**12)
    out = []
    for c, g, lo, hi in rows:
        h = (hi - lo) / 2
        if arm == "matched":
            out.append(
                (
                    c + (lo + hi) / 2,
                    tuple(g[j] * factor for j in active),
                    -h * factor,
                    h * factor,
                )
            )
        else:
            # Match protocol's diagonal moment variance; independently derive per-row halfwidth.
            half = float(np.sqrt(float(h) ** 2 + sum(float(x) ** 2 for x in g)))
            rad = Q(ceil(half * t * 10**12), 10**12)
            out.append((Q(0), (), -rad, rad))
    return tuple(out)


def contains_error(err, r):
    """Exact feasibility for row-sparse (at most one shared latent per row) support."""
    k = len(err[0][1])
    low = [Q(-1)] * k
    high = [Q(1)] * k
    for x, (c, g, a, b) in zip(r, err, strict=True):
        ids = [j for j, v in enumerate(g) if v]
        check(len(ids) <= 1, "not row sparse")
        if not ids:
            if not a <= x - c <= b:
                return False
        else:
            j = ids[0]
            l, u = sorted(((x - c - b) / g[j], (x - c - a) / g[j]))
            low[j] = max(low[j], l)
            high[j] = min(high[j], u)
    return all(a <= b for a, b in zip(low, high, strict=True))


def true_support(ep, o, arm):
    idx = tuple(o["rows"])
    e = error_rows(ep["n"], ep["profile"], ep["family"], arm, idx)
    y = readq(ep["observed"])
    f = readq(ep["truth"])
    return contains_error(e, tuple(y[i] - f[i] for i in idx))


def truth_fe(ep):
    n = ep["n"]
    site = ep["site"]
    a, b, s, z = readq(ep["params"])
    if ep["stratum"] != "outside":
        return fe.fe(n, site, "broad", (a, b, s, z))
    EI = tuple(
        Q((20 + j % 2) * 10**9) / (s + (z if j == site else 0)) for j in range(n)
    )
    out = []
    for P, M in ((100, 0), (0, 40000)):
        u, _ = fe.stiffness_solution(EI, a, b, P, M)
        out.extend(v * (400 if i % 2 else 1) for i, v in enumerate(u))
    return tuple(out)


def verify_cid(ep, o, key, r):
    n = ep["n"]
    idx = tuple(o["rows"])
    arm = "outer" if key == "CID_outer_box" else o["arm"]
    e = error_rows(n, ep["profile"], ep["family"], arm, idx)
    y = tuple(readq(ep["observed"])[i] for i in idx)
    rec = r["receipts"]
    check([x["site"] for x in rec] == list(range(-1, n)), "missing class proof")
    poss = []
    compat = []
    statuses = Counter()
    for x in rec:
        j = x["site"]
        status = x["status"]
        statuses[status] += 1
        if status == "SEPARATED":
            w = readq(x["w"])
            check(len(w) == len(idx) and any(w), "invalid direction")
            lo, _ = old.error_extrema(e, w)
            vs = fe.corner_fe(n, j, "broad")
            gap = (
                min(fe.dot(tuple(v[i] for i in idx), w) for v in vs) + lo - fe.dot(y, w)
            )
            check(gap > 0 and gap == Q(x["gap"]), "false exclusion")
        elif status == "COLLISION":
            p = readq(x["healthy"])
            z = readq(x["zh"])
            f = fe.fe(n, j, "broad", p)
            off = old.offset(e, z)
            check(
                x["damaged"] == [] and x["zd"] == [] and readq(x["reading"]) == y,
                "bad common observation",
            )
            check(
                all(
                    a <= yi - f[i] - c <= b
                    for yi, i, c, (_, _, a, b) in zip(y, idx, off, e, strict=True)
                ),
                "false original membership",
            )
            compat.append(j)
            poss.append(j)
        elif status == "UNKNOWN":
            check(x["method"] == "unverified", "bad unknown")
            poss.append(j)
        else:
            raise ValueError("invalid proof status")
    labels = {int(j >= 0) for j in poss}
    issue = next(iter(labels)) if compat and len(labels) == 1 else None
    check(
        r["site_support"] == poss
        and r["compatible"] == compat
        and r["issued"] == r["forced"] == issue
        and r["rejected"] == (not poss)
        and r["unknown"] == statuses["UNKNOWN"],
        "incorrect CID decision",
    )
    if ep["stratum"] != "outside" and true_support(ep, o, arm):
        check(
            ep["site"] in poss and (issue is None or issue == int(ep["site"] >= 0)),
            "in-support truth excluded or wrong issue",
        )
    if poss:
        vs = [v for j in poss for v in fe.corner_fe(n, j, "broad")]
        held = [i for i in range(len(ep["truth"])) if i not in idx]
        expect = [
            [float(min(v[i] for v in vs)), float(max(v[i] for v in vs))] for i in held
        ]
        check(r["held_interval"] == expect, "incorrect heldout outer bound")
        ps = [
            (a, b, s, z / s) for j in poss for a, b, s, z in fe.corners(n, j, "broad")
        ]
        check(
            np.allclose(
                r["param_width"],
                np.ptp(np.array(ps, float), axis=0),
                rtol=1e-12,
                atol=1e-15,
            ),
            "incorrect parameter enclosure",
        )
    else:
        check(
            r["held_interval"] is None and r["param_width"] is None,
            "bad rejection interval",
        )
    return statuses


def verify(ep):
    n = ep["n"]
    p = ep["profile"]
    family = ep["family"]
    truth = truth_fe(ep)
    y = readq(ep["observed"])
    check(truth == readq(ep["truth"]), "truth FE mismatch")
    e = old.profile(n, p)
    z = ep["latent"]
    res = ep["residual"]
    if family == "bounded":
        off = old.offset(e, readq(z))
        rr = readq(res)
        check(
            all(a <= r <= b for r, (_, _, a, b) in zip(rr, e, strict=True)),
            "bad generated residual",
        )
        check(
            tuple(f + c + r for f, c, r in zip(truth, off, rr, strict=True)) == y,
            "bad bounded truth",
        )
    else:
        for yi, f, (c, g, a, b), r in zip(y, truth, e, map(float, res), strict=True):
            want = (
                float(c)
                + sum(float(x) * float(v) for x, v in zip(g, z, strict=True))
                + r
            )
            check(abs(float(yi - f) - want) <= 5.0001e-10, "bad Gaussian rounding")
    check(
        {(o["design"], o["arm"]) for o in ep["outputs"]}
        == set(product(DESIGNS, ("matched", "naive")))
        and len(ep["outputs"]) == 6,
        "missing acquisition arm",
    )
    status = Counter()
    methods = 0
    for o in ep["outputs"]:
        check(
            tuple(o["rows"]) == fe.expected_rows(n, o["design"]),
            "different acquisition",
        )
        expected = {
            "RM_grid",
            "RM_continuous",
            "BMU",
            "EDMF_sidak",
            "EDMF_bonferroni",
            "EDMF_joint",
            "CID",
        }
        if o["arm"] == "matched":
            expected |= {
                "BMU_bias_prior",
                "RM_grid_grid3",
                "BMU_grid3",
                "EDMF_sidak_grid3",
                "EDMF_bonferroni_grid3",
                "EDMF_joint_grid3",
            }
        if o["arm"] == "matched" and family == "bounded":
            expected.add("CID_outer_box")
        check(set(o["methods"]) == expected, "missing reference")
        for key, r in o["methods"].items():
            methods += 1
            check(
                r["issued"] in (None, 0, 1) and r["forced"] in (None, 0, 1), "bad label"
            )
            check(r["seconds"] >= 0 and r["evaluations"] > 0, "bad evaluation metric")
            if r["kind"] == "certificate":
                status.update(verify_cid(ep, o, key, r))
            if r["kind"] == "posterior":
                if r["rejected"]:
                    check(r["p_damage"] is None, "zero evidence probability")
                else:
                    check(0 <= r["p_damage"] <= 1, "invalid posterior")
            if r["kind"] == "candidate":
                labels = {int(j >= 0) for j in r["site_support"]}
                check(
                    r["issued"] == (next(iter(labels)) if len(labels) == 1 else None),
                    "candidate decision mismatch",
                )
            if key == "RM_continuous":
                check(
                    r["objective"] <= o["methods"]["RM_grid"]["objective"] + 1e-6,
                    "continuous RM worse than grid",
                )
                check(r["kkt_max"] <= r["kkt_tolerance_max"], "KKT metadata")
    return status, methods


def main(n):
    total = Counter()
    episodes = 0
    methods = 0
    for p, f in product(PROFILES, LAWS):
        path = P / f"episodes_{n}_{p}_{f}.json.gz"
        with gzip.open(path, "rt") as h:
            eps = json.load(h)
        check(
            len(eps) == 24 and [e["episode"] for e in eps] == list(range(24)),
            "episode count",
        )
        for e in eps:
            check((e["n"], e["profile"], e["family"]) == (n, p, f), "episode scope")
            status, k = verify(e)
            total.update(status)
            episodes += 1
            methods += k
        print("verified", n, p, f, flush=True)
    out = dict(
        n=n,
        episodes=episodes,
        methods=methods,
        cid_receipts=dict(total),
        fe_cache=fe.fe.cache_info()._asdict(),
    )
    (P / f"independent_{n}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    import sys

    main(int(sys.argv[1]))
