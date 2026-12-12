"""Shared frozen finite population, continuous convex RM, and exact synthetic truth."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import numpy as np
from research.stage44b2 import model as m
from research.stage44b3 import beam
from research.stage44b4.laws import PROFILES, LAWS


@lru_cache(None)
def grid(n, k):
    if k not in (3, 5):
        raise ValueError("frozen grid")
    params = []
    sites = []
    values = []
    prior = []
    exact = []
    for j in range(-1, n):
        axis = [
            tuple(dict.fromkeys(lo + (hi - lo) * Q(i, k - 1) for i in range(k)))
            for lo, hi in m.domain(n, j, "broad")
        ]
        p = list(product(*axis))
        for a, b, s, d in p:
            exact.append((a, b, s, s * d))
            params.append((a, b, s, d))
            sites.append(j)
            values.append(m.response(n, j, "broad", exact[-1]))
            prior.append((0.5 if j < 0 else 0.5 / n) / len(p))
    return dict(
        p=np.array(params, float),
        sites=np.array(sites),
        values=np.array(values, float),
        prior=np.array(prior),
        exact=tuple(exact),
        qvalues=tuple(values),
    )


def draw(n, profile, family):
    rng = np.random.default_rng(
        440400 + n * 100 + PROFILES.index(profile) * 10 + LAWS.index(family)
    )
    e = beam.error(n, profile)
    k = len(e.center)
    g = grid(n, 5)
    for i in range(24):
        stratum = (
            "grid"
            if i < 8
            else "interior"
            if i < 16
            else "edge"
            if i < 20
            else "outside"
        )
        site = -1 if i % 2 == 0 else int(rng.integers(n))
        if stratum == "grid":
            pick = int(rng.choice(np.flatnonzero(g["sites"] == site)))
            p = g["exact"][pick]
        else:
            bds = m.domain(n, site, "broad")
            vals = [
                lo
                + (hi - lo)
                * Q(
                    int(
                        rng.choice([0, 1000])
                        if stratum == "edge"
                        else rng.integers(1, 1000)
                    ),
                    1000,
                )
                for lo, hi in bds
            ]
            a, b, s, d = vals
            if stratum == "outside":
                if site < 0:
                    a = Q(1, 300)
                else:
                    d = Q(1, 9)
            p = (a, b, s, s * d)
            pick = None
        # Allow declared out-of-model truths without changing inference domain.
        truth = tuple(m.dot(c, p) for c in m.coefficients(n, site))
        if family == "bounded":

            def u():
                return Q(
                    int(
                        rng.choice([-1000, 1000])
                        if stratum == "edge"
                        else rng.integers(-1000, 1001)
                    ),
                    1000,
                )

            z = tuple(u() for _ in e.columns)
            residual = tuple(
                (lo + hi) / 2 + (hi - lo) / 2 * u() for lo, hi in e.residual
            )
            error = tuple(x + r for x, r in zip(e.offset(z), residual, strict=True))
        else:
            z = tuple(float(x) for x in rng.normal(0, 1 / np.sqrt(3), len(e.columns)))
            residual = tuple(
                float((lo + hi) / 2)
                + float((hi - lo) / 2) * float(rng.normal(0, 1 / np.sqrt(3)))
                for lo, hi in e.residual
            )
            error = tuple(
                Q(
                    int(
                        round(
                            (
                                float(c)
                                + sum(
                                    t * float(v[j])
                                    for t, v in zip(z, e.columns, strict=True)
                                )
                                + residual[j]
                            )
                            * 10**9
                        )
                    ),
                    10**9,
                )
                for j, c in enumerate(e.center)
            )
        y = tuple(a + b for a, b in zip(truth, error, strict=True))
        yield dict(
            n=n,
            profile=profile,
            family=family,
            episode=i,
            stratum=stratum,
            site=site,
            params=[str(x) for x in p],
            grid_index=pick,
            truth=[str(x) for x in truth],
            observed=[str(x) for x in y],
            latent=[str(x) for x in z],
            residual=[str(x) for x in residual],
        )


# Continuous weighted least squares in normalized coordinates u=(1000*a,1e8*b,s,z).
SCALE = np.array([0.001, 1e-8, 1.0, 1.0])


@lru_cache(None)
def rm_faces(n, site, idx, cov_key):
    cov = np.array(cov_key).reshape(len(idx), len(idx))
    L = np.linalg.cholesky(cov)
    C = np.array(m.coefficients(n, site), float)[list(idx)] * SCALE
    X = np.linalg.solve(L, C)
    bounds = np.array(m.domain(n, site, "broad"), float)
    bounds[:2] /= SCALE[:2, None]
    # Inequalities A u <= b: two per each of a,b,s and the trapezoid.
    A = []
    rhs = []
    for j in range(3):
        v = np.eye(4)[j]
        lo, hi = bounds[j]
        A.extend([-v, v])
        rhs.extend([-lo, hi])
    dl, du = bounds[3]
    A.extend([np.array([0, 0, dl, -1]), np.array([0, 0, -du, 1])])
    rhs.extend([0.0, 0.0])
    A = np.array(A)
    rhs = np.array(rhs)
    faces = []
    # Enumeration of active lower/upper/free coordinates and trapezoid edges;
    # damaged vertices at s endpoint and z edge; healthy z=0 always.
    for aa, bb, ss, zz in product(
        (0, 1, 2), (0, 1, 2), (0, 1, 2), (0, 1, 2) if site >= 0 else (1,)
    ):
        active = [2 * j + (v - 1) for j, v in enumerate((aa, bb, ss, zz)) if v]
        E = A[active]
        f = rhs[active]
        if len(active):
            u0 = np.linalg.lstsq(E, f, rcond=None)[0]
            if np.max(np.abs(E @ u0 - f)) > 1e-10:
                continue
            _, sing, V = np.linalg.svd(E, full_matrices=True)
            rank = sum(sing > 1e-10)
            N = V[rank:].T
        else:
            u0 = np.zeros(4)
            N = np.eye(4)
        XN = X @ N
        M = (
            N @ np.linalg.pinv(XN, rcond=1e-12)
            if N.shape[1]
            else np.zeros((4, len(idx)))
        )
        faces.append((u0 - M @ (X @ u0), M))
    V = np.array(m.vertices(n, site, "broad"), float) / SCALE
    return (
        L,
        X,
        A,
        rhs,
        V,
        np.array([v for v, M in faces]),
        np.array([M for v, M in faces]),
    )


def continuous_rm(n, idx, y, law):
    out = []
    evals = 0
    for site in range(-1, n):
        L, X, A, b, V, offset, mat = rm_faces(
            n, site, tuple(idx), tuple(law.cov.ravel())
        )
        t = np.linalg.solve(L, y - law.center)
        u = offset + mat @ t
        evals += len(u)
        valid = np.all(u @ A.T <= b + 1e-9, axis=1)
        err = u @ X.T - t
        ss = np.sum(err * err, axis=1)
        ss[~valid] = np.inf
        j = int(np.argmin(ss))
        if not np.isfinite(ss[j]):
            raise RuntimeError("no feasible RM face")
        best = u[j]
        g = X.T @ (X @ best - t)
        # convex first-order optimality at all vertices; tolerance relative to scale.
        violation = max(0.0, -float(np.min((V - best) @ g)))
        tol = 1e-7 * (1 + np.linalg.norm(g) * np.max(np.linalg.norm(V - best, axis=1)))
        if violation > tol:
            raise RuntimeError(f"RM KKT gap {violation} > {tol}")
        p = best * SCALE
        out.append((site, float(ss[j]), p, violation, tol))
    return out, evals
