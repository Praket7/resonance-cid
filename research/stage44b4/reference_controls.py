"""Independent numerical reference checks; deterministic test cases, not new performance cohorts."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import exp, log, sqrt
import gzip, json
import numpy as np
from scipy.integrate import quad
from scipy.stats import multivariate_normal, norm, chi2
from scipy.optimize import minimize
from research.stage44b2 import independent as fe
from research.stage44b3 import independent as old
from research.stage44b4 import laws, population, methods, independent as v
from research.stage44b3.joint import Error

P = Path(__file__).resolve().parent


@lru_cache(None)
def basis(n, j):
    (a, A), (b, B), (s, S), (d, D) = fe.limits("broad", j)
    f = fe.fe(n, j, "broad", (a, b, s, s * d))
    ca = tuple(
        (x - y) / (A - a)
        for x, y in zip(fe.fe(n, j, "broad", (A, b, s, s * d)), f, strict=True)
    )
    cb = tuple(
        (x - y) / (B - b)
        for x, y in zip(fe.fe(n, j, "broad", (a, B, s, s * d)), f, strict=True)
    )
    cs = tuple(
        (x - y) / (S - s)
        for x, y in zip(fe.fe(n, j, "broad", (a, b, S, S * d)), f, strict=True)
    )
    cz = (
        tuple(
            (x - y) / (s * (D - d))
            for x, y in zip(fe.fe(n, j, "broad", (a, b, s, s * D)), f, strict=True)
        )
        if D > d
        else (Q(0),) * len(f)
    )
    cs = tuple(x - d * y for x, y in zip(cs, cz, strict=True))
    rows = tuple(zip(ca, cb, cs, cz, strict=True))
    assert tuple(fe.dot(row, (a, b, s, s * d)) for row in rows) == f
    for p in fe.corners(n, j, "broad"):
        assert tuple(fe.dot(row, p) for row in rows) == fe.fe(n, j, "broad", p)
    return rows


def populations():
    count = 0
    for n, k in product((2, 3, 4), (3, 5)):
        g = population.grid(n, k)
        prior = g["prior"]
        sites = g["sites"]
        assert np.isclose(prior.sum(), 1) and np.isclose(prior[sites < 0].sum(), 0.5)
        for j in range(n):
            assert np.isclose(prior[sites == j].sum(), 0.5 / n)
        for j, p, y in zip(sites, g["exact"], g["qvalues"], strict=True):
            assert tuple(fe.dot(row, p) for row in basis(n, int(j))) == y
            count += 1
    return count


def analytic():
    checks = 0
    # Numeric density versus independently integrated conditional uniform density.
    e = Error(
        (Q(1, 10), Q(-1, 10), Q(0)),
        ((Q(1, 2), Q(-1, 4), Q(0)),),
        ((Q(-1, 4), Q(1, 4)),) * 3,
    )
    l = laws.Law(
        np.array([0.1, -0.1, 0.0]),
        np.array([[0.5], [-0.25], [0.0]]),
        np.array([0.25] * 3),
        "bounded",
    )
    for r in [
        (0.0, 0.0, 0.0),
        (0.25, -0.2, 0.1),
        (0.9, -0.1, 0.0),
        (-0.3, 0.1, 0.24),
        (0.1, -0.1, 0.3),
    ]:

        def integrand(z):
            return 0.5 * np.prod(
                [
                    2.0 if abs(x - c - b * z) <= 0.25 else 0.0
                    for x, c, b in zip(
                        r, [0.1, -0.1, 0.0], [0.5, -0.25, 0.0], strict=True
                    )
                ]
            )

        points = []
        for x, c, b in zip(r, [0.1, -0.1, 0.0], [0.5, -0.25, 0.0], strict=True):
            if b:
                points.extend(
                    t for t in ((x - c - 0.25) / b, (x - c + 0.25) / b) if -1 < t < 1
                )
        expected = quad(integrand, -1, 1, points=sorted(set(points)), epsabs=1e-10)[0]
        got = float(np.exp(l.density(np.array(r))))
        assert np.isclose(got, expected, rtol=1e-10, atol=1e-12)
        checks += 1
    # Normal density independently evaluated by SciPy, including determinant.
    for n, p in product((2, 3, 4), laws.PROFILES):
        x = laws.law(n, p, "gaussian").project(fe.expected_rows(n, "force_all"))
        for r in (x.center, x.center + np.linspace(-0.01, 0.01, len(x.center))):
            assert (
                abs(
                    float(x.density(r))
                    - multivariate_normal.logpdf(r, mean=x.center, cov=x.cov)
                )
                < 1e-9
            )
            checks += 1
    # Verify marginal quantiles by integrating an independent trapezoidal density.
    for n, p, alpha in product((2, 3, 4), laws.PROFILES, (0.05, 0.005, 0.1, 0.75)):
        x = laws.law(n, p, "bounded")
        w = x.quantile_width(alpha)
        for i, wi in enumerate(w):
            a = max(float(x.half[i]), sum(abs(x.columns[i])))
            b = min(float(x.half[i]), sum(abs(x.columns[i])))

            def den(t):
                return (
                    1 / (2 * a)
                    if abs(t) <= a - b
                    else (max(0, a + b - abs(t)) / (4 * a * b) if b else 0.0)
                )

            val = quad(
                den,
                -wi,
                wi,
                points=[t for t in (-(a - b), a - b) if -wi < t < wi],
                epsabs=1e-10,
            )[0]
            assert abs(val - (1 - alpha)) < 1e-9
            checks += 1
    w = methods.posterior(np.log([0.1, 0.2, 0.3]), np.array([0.5, 0.25, 0.25]))
    assert np.allclose(w, np.array([0.05, 0.05, 0.075]) / 0.175)
    assert methods.posterior(np.array([-np.inf, -np.inf]), np.array([0.5, 0.5])) is None
    assert methods.decision(0.04, 0.96) == (1, 1) and methods.decision(0.2, 0.8) == (
        1,
        None,
    )
    assert methods.decision(0.5, 0.5) == (None, None)
    assert np.array_equal(
        methods.hpd(np.array([0.5, 0.25, 0.25]), 0.7), [True, True, True]
    )
    # Exact uniform boundary vs zero-volume correlated boundary.
    e1 = Error((Q(0),), (), ((Q(-1, 3), Q(1, 3)),))
    assert np.isfinite(laws.exact_bounded_logdensity(e1, (Q(1, 3),)))
    e2 = Error((Q(0), Q(0)), ((Q(1), Q(1)),), ((Q(-1), Q(1)),) * 2)
    assert laws.exact_bounded_logdensity(e2, (Q(2), Q(2))) == -np.inf
    assert v.contains_error(((Q(0), (Q(1),), Q(-1), Q(1)),) * 2, (Q(2), Q(2)))
    return checks + 8


def optimizer_checks():
    total = 0
    worst = 0.0
    failures = []
    resolved = []
    for n, p, f in product((2, 3, 4), laws.PROFILES, laws.LAWS):
        with gzip.open(P / f"episodes_{n}_{p}_{f}.json.gz", "rt") as h:
            eps = json.load(h)
        # Both labels and all four strata; use all three acquisitions and both assumptions.
        for ep in [eps[i] for i in (0, 1, 8, 9, 16, 17, 20, 21)]:
            y = np.array([float(Q(t)) for t in ep["observed"]])
            for o in ep["outputs"]:
                idx = tuple(o["rows"])
                l = laws.law(n, p, f, o["arm"]).project(idx)
                scale = np.array([0.001, 1e-8, 1.0, 1.0])
                Cinv = np.linalg.inv(l.cov)
                t = y[list(idx)] - l.center
                vals = []
                for j in range(-1, n):
                    C = np.array(basis(n, j), float)[list(idx)] * scale
                    H = C.T @ Cinv @ C
                    g = C.T @ Cinv @ t
                    bounds = np.array(fe.limits("broad", j), float)
                    bounds[:2] /= scale[:2, None]
                    dl, du = bounds[3]
                    slo, shi = bounds[2]
                    bounds[3] = [dl * slo, du * shi]
                    u = np.mean(bounds, axis=1)
                    u[3] = u[2] * (dl + du) / 2

                    def raw(u):
                        r = C @ u - t
                        return float(r @ Cinv @ r)

                    div = max(1.0, raw(u))
                    cons = {
                        "type": "ineq",
                        "fun": lambda u: np.array([u[3] - dl * u[2], du * u[2] - u[3]]),
                        "jac": lambda u: np.array([[0, 0, -dl, 1], [0, 0, du, -1]]),
                    }
                    sol = minimize(
                        lambda u: raw(u) / div,
                        u,
                        jac=lambda u: 2 * (H @ u - g) / div,
                        bounds=bounds,
                        constraints=cons if j >= 0 else (),
                        method="SLSQP",
                        options={"ftol": 1e-12, "maxiter": 200},
                    )
                    if (
                        np.any(sol.x < bounds[:, 0] - 1e-8)
                        or np.any(sol.x > bounds[:, 1] + 1e-8)
                        or not np.all(cons["fun"](sol.x) >= -1e-8)
                    ):
                        raise ValueError("reference optimizer infeasible")
                    vals.append(raw(sol.x))
                    total += 1
                want = min(vals)
                got = o["methods"]["RM_continuous"]["objective"]
                err = abs(want - got) / (1 + abs(got))
                worst = max(worst, err)
                if err > 2e-5:
                    item = [n, p, f, ep["episode"], o["design"], o["arm"], want, got]
                    # An independent numerical optimizer can stop before a zero-residual solution.
                    # Verify a supplied feasible archived point independently; SSE >= 0 globally.
                    rr = o["methods"]["RM_continuous"]
                    par = np.array(rr["estimate"], float)
                    sites = rr["site_support"]
                    verified = False
                    if got < 1e-16:
                        for j in sites:
                            bounds = np.array(fe.limits("broad", j), float)
                            if np.any(par < bounds[:, 0] - 1e-12) or np.any(
                                par > bounds[:, 1] + 1e-12
                            ):
                                continue
                            physical = par.copy()
                            physical[3] *= physical[2]
                            C = np.array(basis(n, j), float)[list(idx)]
                            res = C @ physical - t
                            ss = float(res @ Cinv @ res)
                            if ss < 1e-18:
                                resolved.append(
                                    dict(
                                        case=item,
                                        site=j,
                                        independent_fe_sse=ss,
                                        global_lower_bound=0,
                                        reason="reference SLSQP stopped early; independently checked feasible near-zero residual",
                                    )
                                )
                                verified = True
                                break
                    if not verified:
                        failures.append(item)
    return dict(
        class_optimizations=total,
        max_relative_disagreement=worst,
        disagreements=failures,
        verified_near_zero_reference_failures=resolved,
    )


def boundary_checks():
    checked = 0
    from research.stage44b4.metrics import load

    for ep in load():
        if ep["family"] != "bounded":
            continue
        y = tuple(map(Q, ep["observed"]))
        f = tuple(map(Q, ep["truth"]))
        for o in ep["outputs"]:
            idx = tuple(o["rows"])
            e = laws.support(ep["n"], ep["profile"], "bounded", o["arm"], idx)
            l = laws.law(ep["n"], ep["profile"], "bounded", o["arm"]).project(idx)
            exact = tuple(y[i] - f[i] for i in idx)
            raw = np.array([[float(y[i]) - float(f[i]) for i in idx]])
            got, _ = laws.bounded_logdensity(l, raw, e, lambda i: exact)
            target = laws.exact_bounded_logdensity(e, exact)
            assert bool(np.isfinite(got[0])) == bool(np.isfinite(target))
            if np.isfinite(target):
                assert abs(got[0] - target) < 1e-8
            checked += 1
    return checked


def main():
    a = analytic()
    p = populations()
    b = boundary_checks()
    opt = optimizer_checks()
    result = dict(
        analytic_checks=a,
        exact_FE_population_predictions=p,
        bounded_truth_density_checks=b,
        continuous_RM_independent=opt,
    )
    (P / "reference_controls.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    assert not opt["disagreements"], "independent optimizer discrepancy"


if __name__ == "__main__":
    main()
