"""Observation-level reference methods. No evaluation-truth access during inference."""

from fractions import Fraction as Q
from functools import lru_cache
from time import perf_counter
import numpy as np
from scipy.special import logsumexp
from research.stage44b2 import model as m
from research.stage44b3.joint import Image, Error, solve
from research.stage44b4 import laws, population as p

DESIGNS = ("tip_FM_w", "force_all", "full")


def decision(h, d, threshold=0.95):
    if not np.isfinite(h + d) or h + d <= 0:
        return None, None
    prob = d / (h + d)
    forced = None if abs(prob - 0.5) <= 1e-12 else int(prob > 0.5)
    return forced, forced if max(prob, 1 - prob) >= threshold - 1e-12 else None


def weighted_quantile(v, w, q):
    order = np.argsort(v, kind="stable")
    c = np.cumsum(w[order])
    i = np.searchsorted(c, q * c[-1], side="left")
    return float(v[order[min(i, len(order) - 1)]])


def posterior(loglike, prior):
    if (
        len(loglike) != len(prior)
        or np.any(prior <= 0)
        or not np.isclose(prior.sum(), 1)
    ):
        raise ValueError("bad prior")
    s = loglike + np.log(prior)
    z = logsumexp(s)
    if not np.isfinite(z):
        return None
    w = np.exp(s - z)
    return w / w.sum()


def hpd(w, phi=0.95):
    order = np.argsort(-w, kind="stable")
    i = min(len(w) - 1, int(np.searchsorted(np.cumsum(w[order]), phi)))
    cutoff = w[order[i]]
    return (w >= cutoff) & (w > 0)


def pack_point(site, params, pred, idx, forced, method, elapsed, evals, extra=None):
    held = [i for i in range(len(pred)) if i not in idx]
    d = dict(
        issued=forced,
        forced=forced,
        rejected=False,
        site_support=[int(site)],
        estimate=list(map(float, params)),
        held_point=[float(pred[i]) for i in held],
        held_interval=None,
        param_width=None,
        candidate_count=None,
        p_damage=None,
        seconds=elapsed,
        evaluations=evals,
        kind=method,
    )
    if extra:
        d.update(extra)
    return d


def pack_population(g, w, mask, idx, kind, elapsed, evals, posterior_mode=False):
    if w is None or not mask.any() or not np.any(w > 0):
        return dict(
            issued=None,
            forced=None,
            rejected=True,
            site_support=[],
            estimate=None,
            held_point=None,
            held_interval=None,
            param_width=None,
            candidate_count=0,
            candidate_fraction=0.0,
            p_damage=None,
            seconds=elapsed,
            evaluations=evals,
            kind=kind,
        )
    probs = w / w.sum()
    sites = g["sites"]
    active = np.flatnonzero(mask)
    dmass = float(probs[sites >= 0].sum())
    hmass = float(probs[sites < 0].sum())
    dprob = dmass / (dmass + hmass)
    hprob = hmass / (dmass + hmass)
    if posterior_mode:
        forced, issued = decision(hprob, dprob)
    else:
        # Class survival, not relative candidate population size, determines a label.
        classes = {int(s >= 0) for s in sites[active]}
        issued = forced = next(iter(classes)) if len(classes) == 1 else None
    held = [i for i in range(g["values"].shape[1]) if i not in idx]
    estimate = (probs @ g["p"]).tolist()
    vals = g["values"]
    pp = (probs @ vals).tolist()
    if posterior_mode:
        interval = [
            [
                weighted_quantile(vals[:, i], probs, 0.025),
                weighted_quantile(vals[:, i], probs, 0.975),
            ]
            for i in held
        ]
    else:
        interval = [
            [float(vals[active, i].min()), float(vals[active, i].max())] for i in held
        ]
    return dict(
        issued=issued,
        forced=forced,
        rejected=False,
        site_support=sorted(set(map(int, sites[active]))),
        estimate=estimate,
        held_point=[pp[i] for i in held],
        held_interval=interval,
        param_width=np.ptp(g["p"][active], axis=0).tolist(),
        candidate_count=int(len(active)),
        candidate_fraction=float(len(active) / len(sites)),
        p_damage=dprob if posterior_mode else None,
        seconds=elapsed,
        evaluations=evals,
        kind=kind,
    )


def finite(n, idx, y, law, k=5, bias=False, context=None):
    g = p.grid(n, k)
    pred = g["values"][:, list(idx)]
    res = y - pred
    start = perf_counter()
    u = np.linalg.solve(np.linalg.cholesky(law.cov), (res - law.center).T).T
    ss = np.sum(u * u, axis=1)
    lowh = float(ss[g["sites"] < 0].min())
    lowd = float(ss[g["sites"] >= 0].min())
    tie = abs(lowh - lowd) <= 1e-9 * (1 + min(lowh, lowd))
    j = int(np.argmin(ss))
    label = None if tie else int(g["sites"][j] >= 0)
    # All tied model sites remain plausible under the numerical point-minimizer rule.
    winners = np.abs(ss - ss[j]) <= 1e-9 * (1 + ss[j])
    out = {
        "RM_grid": pack_point(
            g["sites"][j],
            g["p"][j],
            g["values"][j],
            idx,
            label,
            "point",
            perf_counter() - start,
            len(ss),
            dict(
                site_support=sorted(set(map(int, g["sites"][winners]))),
                objective=float(ss[j]),
            ),
        )
    }
    memberships = {"RM_grid": winners}

    def logdensity(current, shift=None):
        if law.family != "bounded" or context is None:
            return current.density(res), 0
        profile, arm, qobs = context
        e = laws.support(n, profile, "bounded", arm, idx)
        if shift is not None:
            c = tuple(
                x + Q(str(shift)) - (x + (a + b) / 2)
                for x, (a, b) in zip(e.center, e.residual, strict=True)
            )
            e = Error(c, e.columns, e.residual)
        return laws.bounded_logdensity(
            current,
            res,
            e,
            lambda i: tuple(
                qobs[j] - g["qvalues"][i][row] for j, row in enumerate(idx)
            ),
        )

    start = perf_counter()
    loglike, boundary = logdensity(law)
    w = posterior(loglike, g["prior"])
    mask = hpd(w) if w is not None else np.zeros(len(ss), bool)
    out["BMU"] = pack_population(
        g, w, mask, idx, "posterior", perf_counter() - start, len(ss), True
    )
    memberships["BMU"] = mask
    out["BMU"]["boundary_exact_checks"] = boundary
    for method in ("sidak", "bonferroni", "joint"):
        start = perf_counter()
        mask = law.accepts(res, method)
        w = g["prior"] * mask
        key = "EDMF_" + method
        out[key] = pack_population(
            g, w, mask, idx, "candidate", perf_counter() - start, len(ss)
        )
        memberships[key] = mask
    if bias:
        start = perf_counter()
        # Zero-centered original law, uncertain common additive bias; integrate with uniform prior.
        parts = [
            logdensity(law.shifted(shift - law.center), shift)
            for shift in (-0.02, -0.01, 0, 0.01, 0.02)
        ]
        ll = np.stack([a for a, _ in parts])
        w = posterior(logsumexp(ll, axis=0) - np.log(5), g["prior"])
        mask = hpd(w) if w is not None else np.zeros(len(ss), bool)
        out["BMU_bias_prior"] = pack_population(
            g, w, mask, idx, "posterior", perf_counter() - start, 5 * len(ss), True
        )
        memberships["BMU_bias_prior"] = mask
        out["BMU_bias_prior"]["boundary_exact_checks"] = sum(b for _, b in parts)
    return out, memberships


def continuous(n, idx, y, law):
    start = perf_counter()
    sol, evals = p.continuous_rm(n, idx, y, law)
    j, ss, param, _, _ = min(sol, key=lambda x: x[1])
    h = sol[0][1]
    d = min(x[1] for x in sol[1:])
    label = None if abs(h - d) <= 1e-9 * (1 + min(h, d)) else int(d < h)
    prediction = np.array(m.coefficients(n, j), float) @ param
    physical = param.copy()
    physical[3] /= physical[2]
    return pack_point(
        j,
        physical,
        prediction,
        idx,
        label,
        "point",
        perf_counter() - start,
        evals,
        dict(
            site_support=[int(x[0]) for x in sol if abs(x[1] - ss) <= 1e-9 * (1 + ss)],
            objective=ss,
            kkt_max=max(x[3] for x in sol),
            kkt_tolerance_max=max(x[4] for x in sol),
        ),
    )


@lru_cache(None)
def class_image(n, site, profile, family, arm, idx):
    return Image(
        tuple(tuple(v[i] for i in idx) for v in m.vertex_responses(n, site, "broad")),
        m.vertices(n, site, "broad"),
        laws.support(n, profile, family, arm, idx),
    )


def cid(n, profile, family, arm, idx, obs):
    start = perf_counter()
    k = len(idx)
    point = Image((tuple(obs),), ((),), Error((Q(0),) * k, (), ((Q(0), Q(0)),) * k))
    records = []
    for j in range(-1, n):
        records.append(
            dict(
                site=j,
                **solve(class_image(n, j, profile, family, arm, tuple(idx)), point),
            )
        )
    compatible = [x["site"] for x in records if x["status"] == "COLLISION"]
    possible = [x["site"] for x in records if x["status"] != "SEPARATED"]
    labels = {int(j >= 0) for j in possible}
    issued = next(iter(labels)) if compatible and len(labels) == 1 else None
    held = [i for i in range(len(m.rows(n))) if i not in idx]
    interval = None
    width = None
    if possible:
        vs = [v for j in possible for v in m.vertex_responses(n, j, "broad")]
        interval = [
            [float(min(v[i] for v in vs)), float(max(v[i] for v in vs))] for i in held
        ]
        pars = [
            (a, b, s, z / s)
            for j in possible
            for a, b, s, z in m.vertices(n, j, "broad")
        ]
        width = np.ptp(np.array(pars, float), axis=0).tolist()
    return dict(
        issued=issued,
        forced=issued,
        rejected=not possible,
        site_support=possible,
        compatible=compatible,
        estimate=None,
        held_point=None,
        held_interval=interval,
        param_width=width,
        candidate_count=None,
        p_damage=None,
        seconds=perf_counter() - start,
        evaluations=len(records),
        kind="certificate",
        unknown=sum(x["status"] == "UNKNOWN" for x in records),
        receipts=records,
    )


def eval_episode(ep):
    n = ep["n"]
    profile = ep["profile"]
    family = ep["family"]
    qobs = tuple(map(Q, ep["observed"]))
    qtruth = tuple(map(Q, ep["truth"]))
    obs = np.array(qobs, float)
    truth = np.array(qtruth, float)
    actual = tuple(map(Q, ep["params"]))
    site = ep["site"]
    outputs = []
    for design in DESIGNS:
        idx = m.subset(n, design)
        y = obs[list(idx)]
        for arm in laws.ARMS:
            law = laws.law(n, profile, family, arm).project(idx)
            methods, masks = finite(
                n,
                idx,
                y,
                law,
                5,
                bias=arm == "matched",
                context=(profile, arm, tuple(qobs[i] for i in idx)),
            )
            methods["RM_continuous"] = continuous(n, idx, y, law)
            for key, mask in masks.items():
                # Evaluation only: check exact truth identity, never used to infer.
                g = p.grid(n, 5)
                hits = [
                    i
                    for i, v in enumerate(g["exact"])
                    if v == actual and g["sites"][i] == site
                ]
                methods[key]["true_instance_retained"] = (
                    bool(mask[hits[0]]) if hits else None
                )
                if key.startswith("EDMF_"):
                    methods[key]["true_residual_accepted"] = bool(
                        law.accepts((obs - truth)[list(idx)], key.removeprefix("EDMF_"))
                    )
            if arm == "matched":
                small, ms = finite(
                    n,
                    idx,
                    y,
                    law,
                    3,
                    context=(profile, arm, tuple(qobs[i] for i in idx)),
                )
                for key, mask in ms.items():
                    g = p.grid(n, 3)
                    hits = [
                        i
                        for i, v in enumerate(g["exact"])
                        if v == actual and g["sites"][i] == site
                    ]
                    small[key]["true_instance_retained"] = (
                        bool(mask[hits[0]]) if hits else None
                    )
                    if key.startswith("EDMF_"):
                        small[key]["true_residual_accepted"] = bool(
                            law.accepts(
                                (obs - truth)[list(idx)], key.removeprefix("EDMF_")
                            )
                        )
                    methods[key + "_grid3"] = small[key]
            methods["CID"] = cid(
                n, profile, family, arm, idx, tuple(qobs[i] for i in idx)
            )
            if arm == "matched" and family == "bounded":
                methods["CID_outer_box"] = cid(
                    n, profile, family, "outer", idx, tuple(qobs[i] for i in idx)
                )
            outputs.append(
                dict(design=design, arm=arm, rows=list(idx), methods=methods)
            )
    return dict(**ep, outputs=outputs)
