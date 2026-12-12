"""Independent finite-grid reference replay from independently assembled FE matrices."""

from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from pathlib import Path
from collections import Counter
from math import sqrt
import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm, chi2
import gzip, json, sys
from research.stage44b7 import independent as v

P = Path(__file__).resolve().parent


@lru_cache(None)
def grid(t):
    X = []
    site = []
    par = []
    prior = []
    exact = []
    checks = 0
    d = v.dof(t)
    for j in (-1,) + v.SITES[t]:
        n = len(v.root(t, j))
        p = list(product(tuple(Q(i, 2) for i in range(-2, 3)), repeat=n))
        origin = (Q(0),) * n
        K0 = v.K(t, j, origin)
        terms = []
        for k in range(n):
            z = list(origin)
            z[k] = Q(1)
            terms.append(v.add(v.K(t, j, tuple(z)), v.mul(K0, -1)))
        A = np.array(K0, float) + np.einsum(
            "ij,jkl->ikl", np.array(p, float), np.array(terms, float)
        )
        F = np.array(v.elements(t)[5], float).T
        U = np.linalg.solve(A, np.broadcast_to(F, A.shape[:-2] + F.shape))
        a = np.column_stack([1000 * U[:, d * i + k, l] for l, i, k in v.elements(t)[4]])
        # Independent exact solves at all latent corners, center and deterministic extra indices.
        ids = {
            0,
            len(p) // 2,
            len(p) - 1,
            *(i for i, z in enumerate(p) if all(abs(x) == 1 for x in z)),
            *(i for i in range(0, len(p), max(1, len(p) // 17))),
        }
        for i in ids:
            assert (
                np.max(np.abs(a[i] - np.array(v.response(t, j, p[i]), float))) < 1e-10
            )
            checks += 1
        X.extend(a)
        site.extend([j] * len(p))
        exact.extend(p)
        par.extend([x + (Q(0),) * (4 - n) for x in p])
        prior.extend([(0.5 if j < 0 else 0.5 / 3) / len(p)] * len(p))
    g = dict(
        values=np.array(X),
        sites=np.array(site),
        params=np.array(par, float),
        prior=np.array(prior),
        exact=tuple(exact),
        exact_checks=checks,
    )
    assert (
        abs(g["prior"].sum() - 1) < 1e-12
        and abs(g["prior"][g["sites"] < 0].sum() - 0.5) < 1e-12
    )
    return g


def exact_log(e, res):
    z = len(e[0][1])
    lo = [Q(-1)] * z
    hi = [Q(1)] * z
    log = 0.0
    for x, (c, g, a, b) in zip(res, e):
        log -= np.log(float(b - a))
        ids = [k for k, x in enumerate(g) if x]
        if not ids:
            if not a <= x - c <= b:
                return -np.inf
        else:
            k = ids[0]
            l, u = sorted(((x - c - b) / g[k], (x - c - a) / g[k]))
            lo[k] = max(lo[k], l)
            hi[k] = min(hi[k], u)
    for l, u in zip(lo, hi):
        if l >= u:
            return -np.inf
        log += np.log(float((u - l) / 2))
    return log


def evaluate(e, o, g):
    t = e["topology"]
    p = e["profile"]
    f = e["family"]
    idx = tuple(o["rows"])
    y = tuple(Q(e["observed"][i]) + Q(o["shift"]) for i in idx)
    E = v.error(t, p, Q(1), idx)
    c = np.array([float(x) for x, _, _, _ in E])
    B = np.array([g for _, g, _, _ in E], float)
    B = B[:, np.any(B != 0, axis=0)]
    half = np.array([float((b - a) / 2) for _, _, a, b in E])
    cov = (B @ B.T + np.diag(half**2)) / 3
    x = np.array(y, float) - g["values"][:, idx] - c
    C = np.linalg.inv(cov)
    ss = np.einsum("ij,jk,ik->i", x, C, x)
    j = int(np.argmin(ss))
    h = ss[g["sites"] < 0].min()
    d = ss[g["sites"] >= 0].min()
    label = None if abs(h - d) <= 1e-9 * (1 + min(h, d)) else int(d < h)
    rm = o["methods"]["RM_grid"]
    assert rm["issued"] == label and abs(rm["objective"] - ss[j]) <= 1e-8 * (1 + ss[j])
    boundaries = 0
    if f == "gaussian":
        ll = -0.5 * (ss + np.linalg.slogdet(cov)[1] + len(idx) * np.log(2 * np.pi))
    else:
        active = np.any(B != 0, axis=1)
        valid = np.all(np.abs(x[:, ~active]) <= half[~active], axis=1)
        near = (
            np.any(np.abs(np.abs(x[:, ~active]) - half[~active]) <= 1e-10, axis=1)
            if (~active).any()
            else np.zeros(len(x), bool)
        )
        ll = np.full(len(x), -np.log(2 * half).sum())
        for col in B.T:
            k = col != 0
            u = (x[:, k] + half[k]) / col[k]
            l = (x[:, k] - half[k]) / col[k]
            L = np.maximum(-1, np.max(np.minimum(l, u), axis=1))
            U = np.minimum(1, np.min(np.maximum(l, u), axis=1))
            z = (U - L) / 2
            near |= np.abs(U - L) <= 1e-8
            valid &= z > 0
            with np.errstate(divide="ignore", invalid="ignore"):
                ll += np.log(np.maximum(z, 0))
        ll[~valid] = -np.inf
        for i in np.flatnonzero(near):
            a = v.response(t, int(g["sites"][i]), g["exact"][i])
            ll[i] = exact_log(E, tuple(b - a[r] for b, r in zip(y, idx)))
            boundaries += 1
    s = ll + np.log(g["prior"])
    total = logsumexp(s)
    bm = o["methods"]["BMU"]
    if not np.isfinite(total):
        assert bm["rejected"] and bm["p_damage"] is None
    else:
        w = np.exp(s - total)
        d = w[g["sites"] >= 0].sum()
        h = w[g["sites"] < 0].sum()
        prob = d / (d + h)
        assert abs(prob - bm["p_damage"]) < 1e-8
        forced = None if abs(prob - 0.5) <= 1e-12 else int(prob > 0.5)
        assert bm["issued"] == (forced if max(prob, 1 - prob) >= 0.95 - 1e-12 else None)
    for kind in ("sidak", "bonferroni", "joint"):
        if kind == "joint" and f == "gaussian":
            mask = ss <= chi2.ppf(0.95, len(idx)) + 1e-12
        elif kind == "joint":
            tscale = 0.95 ** (1 / (len(idx) + B.shape[1]))
            width = half * tscale
            active = np.any(B != 0, axis=1)
            mask = np.all(np.abs(x[:, ~active]) <= width[~active] + 1e-12, axis=1)
            for col in B.T:
                k = col != 0
                l = (x[:, k] - width[k]) / col[k]
                u = (x[:, k] + width[k]) / col[k]
                mask &= (
                    np.maximum(-tscale, np.max(np.minimum(l, u), axis=1))
                    <= np.minimum(tscale, np.min(np.maximum(l, u), axis=1)) + 1e-12
                )
        else:
            alpha = 1 - 0.95 ** (1 / len(idx)) if kind == "sidak" else 0.05 / len(idx)
            if f == "gaussian":
                width = norm.isf(alpha / 2) * np.sqrt(np.diag(cov))
            else:
                a = np.maximum(np.abs(B).sum(axis=1), half)
                b = np.minimum(np.abs(B).sum(axis=1), half)
                width = np.where(
                    alpha >= b / a, a * (1 - alpha), a + b - np.sqrt(4 * a * b * alpha)
                )
            mask = np.all(np.abs(x) <= width + 1e-12, axis=1)
        r = o["methods"]["EDMF_" + kind]
        sites = set(map(int, g["sites"][mask]))
        lab = {int(j >= 0) for j in sites}
        assert (
            r["candidate_count"] == int(mask.sum())
            and r["site_support"] == sorted(sites)
            and r["issued"] == (next(iter(lab)) if len(lab) == 1 else None)
        )
    return boundaries


def main(t):
    g = grid(t)
    n = 0
    bc = 0
    for p, f in product(("independent", "common"), ("bounded", "gaussian")):
        with gzip.open(P / f"fresh_obs_{t}_{p}_{f}.json.gz", "rt") as h:
            eps = json.load(h)["episodes"]
        for e in eps:
            for o in e["outputs"]:
                bc += evaluate(e, o, g)
                n += 1
    out = dict(
        topology=t,
        acquisitions=n,
        finite_method_decision_checks=5 * n,
        exact_grid_point_checks=g["exact_checks"],
        boundary_exact_checks=bc,
        grid_size=len(g["sites"]),
    )
    (P / f"reference_check_{t}.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    main(sys.argv[1])
