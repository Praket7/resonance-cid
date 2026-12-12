"""Finite witness-cut design, actual nonlinear forces and exact interval covers."""

import argparse
from collections import Counter
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import random
import resource
import time
import model as m

HERE = Path(__file__).resolve().parent
SETTINGS = json.loads((HERE / "settings.json").read_text())


def write(name, data):
    p = HERE / name
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    tmp.replace(p)


def minimal(cuts):
    keep = []
    for c in sorted(set(cuts), key=lambda x: (x.bit_count(), x)):
        if not any(x & c == x for x in keep):
            keep.append(c)
    return tuple(keep)


def seed_bank(n):
    start = time.perf_counter()
    hpts = m.sample_points(-1)
    H = [m.force(n, -1, p) for p in hpts]
    result = []
    pair_count = 0
    for site in range(n):
        found = {}
        dpts = m.sample_points(site)
        D = [m.force(n, site, p) for p in dpts]
        for h, yh in zip(hpts, H, strict=True):
            for d, yd in zip(dpts, D, strict=True):
                pair_count += 1
                r = m.differing(yh, yd)
                cut = m.group_cut(n, r)
                if cut not in found:
                    found[cut] = dict(
                        site=site,
                        h=m.pack_point(h),
                        d=m.pack_point(d),
                        row_cut=r,
                        cut=cut,
                    )
        result.extend(found[c] for c in minimal(found))
    return result, dict(
        pairs=pair_count, seconds=time.perf_counter() - start, retained=len(result)
    )


def master(n, cuts, objective):
    cuts = minimal(cuts)
    if 0 in cuts:
        return dict(status="INFEASIBLE", states=0)
    costs = [1 if objective == "count" else g["cost"] for g in m.catalog(n)]
    states = 0

    class Budget(Exception):
        pass

    @lru_cache(maxsize=None)
    def f(remaining):
        nonlocal states
        states += 1
        if states > SETTINGS["master_state_budget"]:
            raise Budget
        if not remaining:
            return (0, 0)
        c = min(remaining, key=lambda x: (x.bit_count(), x))
        best = None
        for j in m.bits(c):
            bit = 1 << j
            v, mask = f(tuple(x for x in remaining if not x & bit))
            candidate = (v + costs[j], mask | bit)
            if best is None or candidate < best:
                best = candidate
        return best

    try:
        v, mask = f(cuts)
        return dict(status="OPTIMAL", value=v, mask=mask, states=states, cuts=len(cuts))
    except Budget:
        disjoint = 0
        lb = 0
        for c in cuts:
            if not c & disjoint:
                disjoint |= c
                lb += min(costs[j] for j in m.bits(c))
        return dict(status="LOWER_BOUND", value=lb, states=states, cuts=len(cuts))


def run_case(n):
    start = time.perf_counter()
    seeds, seed_stats = seed_bank(n)
    print("seed", n, seed_stats, flush=True)
    cuts = {w["cut"]: w for w in seeds}
    receipts = {}
    designs = {}
    counts = Counter()

    def pair(site, rows, method="monotone", budget=None, depth=None):
        if budget is None:
            budget = SETTINGS["pair_node_budget"]
        if depth is None:
            depth = SETTINGS["pair_depth_budget"]
        key = f"{method}:{budget}:{depth}:{site}:{rows}"
        counts["requests"] += 1
        if key not in receipts:
            seed = next(
                (w for w in seeds if w["site"] == site and not w["row_cut"] & rows),
                None,
            )
            t = time.perf_counter()
            r = m.oracle(n, site, rows, method, budget, depth, seed)
            receipts[key] = dict(
                site=site, rows=rows, method=method, budget=budget, depth=depth, **r
            )
            counts["calls"] += 1
            counts["nodes"] += r["nodes"]
            counts[r["status"]] += 1
            counts["oracle_us"] += round((time.perf_counter() - t) * 1e6)
        return key, receipts[key]

    def evaluate(mask):
        key = str(mask)
        if key in designs:
            return designs[key]
        rows = m.rows_for(n, mask)
        ids = []
        status = "SEPARATED"
        for site in range(n):
            rid, r = pair(site, rows)
            ids.append(rid)
            if r["status"] == "COLLISION":
                w = m.witness(n, site, m.vec(r["h"]), m.vec(r["d"]))
                m.need(not w["cut"] & mask, "collision does not violate cut")
                cuts.setdefault(w["cut"], w)
                status = "COLLISION"
                break
            if r["status"] == "UNKNOWN":
                status = "UNKNOWN"
        result = dict(mask=mask, status=status, receipts=ids)
        designs[key] = result
        return result

    full = (1 << (3 * n)) - 1
    if evaluate(full)["status"] != "SEPARATED":
        raise RuntimeError("full design not certified under predeclared contract")
    initial = {}
    for objective in ("count", "workload"):
        history = []
        best = full
        for _ in range(SETTINGS["master_iteration_budget"]):
            out = master(n, cuts, objective)
            history.append(out)
            if out["status"] != "OPTIMAL":
                break
            candidate = out["mask"]
            status = evaluate(candidate)["status"]
            out["oracle_status"] = status
            if status == "SEPARATED":
                best = candidate
                break
            if status == "UNKNOWN":
                break
        initial[objective] = dict(history=history, best=best)
        print("master", n, objective, history[-1], flush=True)
    # Each order is fixed before use. Every removal uses the same oracle.
    rng = random.Random(SETTINGS["greedy_seed"])
    base = list(range(3 * n))
    orders = [base, base[::-1]]
    for _ in range(SETTINGS["greedy_random_orders"]):
        a = base.copy()
        rng.shuffle(a)
        orders.append(a)
    greedy = []
    for idx, order in enumerate(orders):
        mask = full
        before = counts.copy()
        t = time.perf_counter()
        attempts = []
        for j in order:
            candidate = mask & ~(1 << j)
            result = evaluate(candidate)
            attempts.append([j, candidate, result["status"]])
            if result["status"] == "SEPARATED":
                mask = candidate
        greedy.append(
            dict(
                order=order,
                index=idx,
                mask=mask,
                count=m.cost(n, mask, "count"),
                workload=m.cost(n, mask, "workload"),
                attempts=attempts,
                new_calls=counts["calls"] - before["calls"],
                seconds=time.perf_counter() - t,
            )
        )
        print("greedy", n, idx, greedy[-1]["count"], greedy[-1]["workload"], flush=True)
    opt = {}
    for objective in ("count", "workload"):
        candidates = [d["mask"] for d in designs.values() if d["status"] == "SEPARATED"]
        best = min(candidates, key=lambda a: (m.cost(n, a, objective), a))
        lower = master(n, cuts, objective)
        upper = m.cost(n, best, objective)
        m.need(lower["value"] <= upper, "bound contradiction")
        opt[objective] = dict(
            status="OPTIMAL" if lower["value"] == upper else "BOUNDED",
            lower=lower["value"],
            upper=upper,
            mask=best,
            groups=[m.catalog(n)[i]["name"] for i in m.bits(best)],
            lower_master=lower,
            initial=initial[objective],
        )
    # Root-only and adaptive methods on exactly the same masks and sites.
    compare = []
    for mask in sorted(set([full] + [v["mask"] for v in opt.values()])):
        rows = m.rows_for(n, mask)
        for site in range(n):
            for method in ("monotone", "generic"):
                for budget in (1, SETTINGS["baseline_node_budget"]):
                    rid, r = pair(
                        site, rows, method, budget, SETTINGS["baseline_depth_budget"]
                    )
                    compare.append(
                        dict(
                            mask=mask,
                            site=site,
                            method=method,
                            budget=budget,
                            status=r["status"],
                            nodes=r["nodes"],
                            receipt=rid,
                        )
                    )
        print("comparison", n, mask, flush=True)
    # Zero budget is a deliberately unprocessed problem, not an infeasibility proof.
    zero = m.oracle(n, 0, m.rows_for(n, full), budget=0)
    m.need(zero["status"] == "UNKNOWN", "zero budget must abstain")
    payload = dict(
        n=n,
        settings_sha256=hashlib.sha256(
            (HERE / "settings.json").read_bytes()
        ).hexdigest(),
        coordinates=[list(x) for x in m.coordinates(n)],
        catalog=m.catalog(n),
        seed_stats=seed_stats,
        cuts=list(cuts.values()),
        receipts=receipts,
        designs=designs,
        optima=opt,
        greedy=greedy,
        comparison=compare,
        negative_controls=dict(ambiguity=m.ambiguity(n), zero_budget=zero),
        timing=dict(
            total_seconds=time.perf_counter() - start,
            peak_rss_raw=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            peak_rss_unit="bytes on macOS, KiB on Linux",
            **counts,
        ),
    )
    write(f"case_{n}.json", payload)
    print(
        "completed",
        n,
        {
            k: {a: v[a] for a in ("status", "lower", "upper", "groups")}
            for k, v in opt.items()
        },
        payload["timing"],
        flush=True,
    )
    return payload


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--size", type=int, choices=SETTINGS["sizes"], required=True)
    run_case(p.parse_args().size)
