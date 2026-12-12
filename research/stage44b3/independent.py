"""Independent B3 checker; uses B2's independently assembled rational FE, never B3 production."""

from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json
from research.stage44b2 import independent as fe

P = Path(__file__).resolve().parent
PROFILES = ("independent", "common", "opposing", "calibration", "perfect")
NAMES = ("empty", "tip_F_w", "tip_FM_w", "force_all_w", "force_all", "full")
check = fe.check
q = fe.q
vec = fe.vec
dot = fe.dot


@lru_cache(None)
def profile(n, name):
    check(type(n) is int and n in (2, 3, 4) and name in PROFILES, "bad profile")
    k = 4 * (n + 1)
    block = k // 2
    rows = []
    for i in range(k):
        load = i // block
        amp = F(4 + load, 100)
        if name == "independent":
            rows.append((F(1, 100), (), -amp, amp))
            continue
        if name == "perfect":
            row = [F(0)] * 2
            row[load] = amp
            rows.append((F(1, 100), tuple(row), F(0), F(0)))
            continue
        row = [F(0)] * 2
        channel = i % 2 if name == "calibration" else load
        row[channel] = (amp - F(1, 100)) * (-1 if name == "opposing" and i % 2 else 1)
        rows.append((F(1, 200), tuple(row), F(-1, 200), F(3, 200)))
    return tuple(rows)


def marginals(rows):
    return tuple(
        (c + l - sum(map(abs, g)), c + u + sum(map(abs, g))) for c, g, l, u in rows
    )


def offset(rows, z):
    z = vec(z, len(rows[0][1]))
    check(all(abs(x) <= 1 for x in z), "inadmissible joint latent")
    return tuple(c + dot(g, z) for c, g, l, u in rows)


def observed_center(n, site, params, rows, z):
    v = fe.fe(n, site, "broad", vec(params, 4))
    return tuple(x + y for x, y in zip(v, offset(rows, z), strict=True))


def error_extrema(rows, w):
    # Deliberately enumerate all shared latent corners, then signed residual endpoints.
    dims = len(rows[0][1])
    vals = [dot(w, offset(rows, z)) for z in product((-1, 1), repeat=dims)]
    lo = min(vals) + sum(
        t * (l if t >= 0 else u) for t, (_, _, l, u) in zip(w, rows, strict=True)
    )
    hi = max(vals) + sum(
        t * (u if t >= 0 else l) for t, (_, _, l, u) in zip(w, rows, strict=True)
    )
    return lo, hi


def cut_from(r):
    n, j, p = r["n"], r["site"], r["profile"]
    rows = profile(n, p)
    h = observed_center(n, -1, r["healthy"], rows, r["zh"])
    d = observed_center(n, j, r["damaged"], rows, r["zd"])
    differing = [
        i
        for i, (a, b, (_, _, l, u)) in enumerate(zip(h, d, rows, strict=True))
        if max(a + l, b + l) > min(a + u, b + u)
    ]
    check(not set(differing) & set(r["rows"]), "witness not compatible")
    return sum(1 << i for i in {i // 2 for i in differing})


def verify(r):
    n, j, p = (r[k] for k in ("n", "site", "profile"))
    check(
        type(n) is int and n in (2, 3, 4) and type(j) is int and 0 <= j < n, "bad case"
    )
    rows = profile(n, p)
    idx = r["rows"]
    k = len(rows)
    check(
        isinstance(idx, list)
        and all(type(i) is int and 0 <= i < k for i in idx)
        and len(set(idx)) == len(idx),
        "invalid rows",
    )
    status = r["status"]
    if status == "SEPARATED":
        v = vec(r["w"], len(idx))
        check(any(v), "zero direction")
        w = [F(0)] * k
        for i, t in zip(idx, v, strict=True):
            w[i] = t
        h = fe.corner_fe(n, -1, "broad")
        d = fe.corner_fe(n, j, "broad")
        lo, hi = error_extrema(rows, w)
        gap = min(dot(x, w) for x in h) + lo - max(dot(x, w) for x in d) - hi
        check(gap > 0 and q(r["gap"]) == gap, "incorrect strict gap")
        check(
            r["method"] in ("marginal", "joint_direction"), "invalid separation method"
        )
        if r["method"] == "marginal":
            check(sum(x != 0 for x in v) == 1, "not marginal")
    elif status == "COLLISION":
        h = observed_center(n, -1, r["healthy"], rows, r["zh"])
        d = observed_center(n, j, r["damaged"], rows, r["zd"])
        y = vec(r["reading"], len(idx))
        for i, v in zip(idx, y, strict=True):
            _, _, lo, hi = rows[i]
            check(
                lo <= v - h[i] <= hi and lo <= v - d[i] <= hi, "false joint collision"
            )
        check(
            r["method"] in ("center", "joint_point", "active_exact"),
            "bad collision method",
        )
        if r["method"] == "center":
            for j0, params, z in [
                (-1, r["healthy"], r["zh"]),
                (j, r["damaged"], r["zd"]),
            ]:
                corners = fe.corners(n, j0, "broad")
                check(
                    vec(params, 4)
                    == tuple(
                        sum(v, F(0)) / len(corners) for v in zip(*corners, strict=True)
                    )
                    and not any(vec(z, len(rows[0][1]))),
                    "false center",
                )
        cut_from(r)
    elif status == "UNKNOWN":
        check(r["method"] == "unverified", "bad unknown")
    else:
        raise ValueError("invalid status")
    return status


def group_rows(n, mask):
    check(type(mask) is int and 0 <= mask < 1 << (2 * (n + 1)), "bad mask")
    return tuple(i for i in range(4 * (n + 1)) if mask >> (i // 2) & 1)


def cost(n, mask, obj):
    group_rows(n, mask)
    check(obj in ("count", "workload"), "bad objective")
    return sum(
        (1 if obj == "count" else 2 if i < n + 1 else 3)
        for i in range(2 * (n + 1))
        if mask >> i & 1
    )


def verify_all(data, baseline):
    records = data["records"]
    seen = {}
    for i, r in enumerate(records):
        key = (r["n"], r["site"], r["profile"], tuple(r["rows"]))
        check(key not in seen, "duplicate query")
        seen[key] = (i, verify(r))

    def get(i):
        check(type(i) is int and 0 <= i < len(records), "bad receipt reference")
        return records[i]

    expected = {
        (n, j, p, d)
        for n in (2, 3, 4)
        for j in range(n)
        for p in PROFILES
        for d in NAMES
    }
    bkeys = set()
    counts = Counter()
    ref = {
        (r["n"], r["site"], r["design"]): r["status"]
        for r in baseline
        if r["regime"] == "broad_noisy"
    }
    nesting = 0
    benchmark = {}
    for x in data["benchmark"]:
        n, j, p, d = (x[k] for k in ("n", "site", "profile", "design"))
        key = (n, j, p, d)
        check(key in expected and key not in bkeys, "bad benchmark entry")
        bkeys.add(key)
        r = get(x["receipt"])
        check(
            (r["n"], r["site"], r["profile"], tuple(r["rows"]))
            == (n, j, p, fe.expected_rows(n, d)),
            "benchmark receipt mismatch",
        )
        status = r["status"]
        counts[p, status] += 1
        benchmark[key] = status
        old = ref[n, j, d]
        check(
            not (old == "SEPARATED" and status == "COLLISION"),
            "contradiction to marginal outer box",
        )
        if p == "independent":
            check(status == old, "independent baseline changed")
        nesting += 1
    check(bkeys == expected, "missing benchmark")
    for n in (2, 3, 4):
        for p in PROFILES:
            check(
                marginals(profile(n, p))
                == fe.err(n, "broad_noisy", tuple(range(4 * (n + 1)))),
                "marginal support mismatch",
            )
        for j in range(n):
            for d in NAMES:
                check(
                    not (
                        benchmark[n, j, "perfect", d] == "COLLISION"
                        and benchmark[n, j, "common", d] == "SEPARATED"
                    ),
                    "perfect-common containment contradiction",
                )
                nesting += 1
    # Check all actual nested measurement sets, including additional search queries.
    partitions = {}
    for r in records:
        partitions.setdefault((r["n"], r["site"], r["profile"]), []).append(r)
    for rs in partitions.values():
        for a, b in product(rs, repeat=2):
            if set(a["rows"]) < set(b["rows"]):
                check(
                    not (a["status"] == "SEPARATED" and b["status"] == "COLLISION"),
                    "projection contradiction",
                )
                nesting += 1
    ds = set()
    enum = 0
    cut_count = 0
    upper_count = 0
    design_status = Counter()
    for d in data["designs"]:
        n, p, obj = (d[k] for k in ("n", "profile", "objective"))
        check(
            n in (2, 3, 4)
            and p in PROFILES
            and obj in ("count", "workload")
            and (n, p, obj) not in ds,
            "bad design result",
        )
        ds.add((n, p, obj))
        cuts = set()
        full = (1 << (2 * (n + 1))) - 1
        check(
            len(d["attempted"]) <= 40
            and len(set(d["attempted"])) == len(d["attempted"]),
            "invalid proposal log",
        )
        for m in d["attempted"]:
            group_rows(n, m)
        for c in d["cuts"]:
            r = get(c["receipt"])
            mask = c["mask"]
            check(
                type(mask) is int and 0 <= mask <= full and mask not in cuts, "bad cut"
            )
            check(
                r["n"] == n
                and r["profile"] == p
                and r["status"] == "COLLISION"
                and cut_from(r) == mask,
                "invalid original-witness cut",
            )
            cuts.add(mask)
            cut_count += 1
        feasible = [m for m in range(full + 1) if all(m & c for c in cuts)]
        enum += full + 1
        lower = min((cost(n, m, obj) for m in feasible), default=None)
        check(d["lower"] == lower, "incorrect lower bound")
        upper = d["upper_mask"]
        if upper is None:
            check(d["upper"] is None and not d["upper_receipts"], "false upper")
        else:
            check(
                upper in feasible and d["upper"] == cost(n, upper, obj),
                "incorrect upper",
            )
            check(len(d["upper_receipts"]) == n, "missing upper proof")
            sites = set()
            for i in d["upper_receipts"]:
                r = get(i)
                check(
                    r["n"] == n
                    and r["profile"] == p
                    and tuple(r["rows"]) == group_rows(n, upper)
                    and r["status"] == "SEPARATED",
                    "invalid upper proof",
                )
                sites.add(r["site"])
                upper_count += 1
            check(sites == set(range(n)), "missing site")
        expected_status = (
            "IMPOSSIBLE"
            if not feasible
            else "OPTIMAL"
            if upper is not None and lower == d["upper"]
            else "BOUNDED"
            if upper is not None
            else "UNKNOWN"
        )
        check(d["status"] == expected_status, "false design status")
        if not feasible:
            check(
                0 in cuts,
                "impossibility needs empty cut (full mask hits every nonempty cut)",
            )
        design_status[expected_status] += 1
    check(len(ds) == 30, "missing design")
    return dict(
        records=len(records),
        statuses=dict(Counter(x["status"] for x in records)),
        benchmark_counts={
            p: {s: counts[p, s] for s in ("SEPARATED", "COLLISION", "UNKNOWN")}
            for p in PROFILES
        },
        nesting_checks=nesting,
        design_status=dict(design_status),
        enumerated_masks=enum,
        cut_references=cut_count,
        upper_references=upper_count,
        fe_cache=fe.fe.cache_info()._asdict(),
    )


if __name__ == "__main__":
    data = json.loads((P / "receipts.json").read_text())
    baseline = json.loads((P.parent / "stage44b2/receipts.json").read_text())["records"]
    r = verify_all(data, baseline)
    (P / "independent_results.json").write_text(json.dumps(r, indent=2) + "\n")
    print(json.dumps(r, indent=2))
