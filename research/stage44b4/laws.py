"""Declared stochastic laws, separately from deterministic B3 support."""

from fractions import Fraction as Q
from dataclasses import dataclass
from math import ceil, sqrt
import numpy as np
from scipy.stats import norm, chi2
from research.stage44b3.joint import Error
from research.stage44b3 import beam

PROFILES = ("independent", "common", "calibration")
LAWS = ("bounded", "gaussian")
ARMS = ("matched", "naive")
ALPHA = 0.05


@dataclass(frozen=True)
class Law:
    center: np.ndarray
    columns: np.ndarray  # rows x latent dims
    half: np.ndarray
    family: str

    def __post_init__(self):
        c, B, h = self.center, self.columns, self.half
        if (
            c.ndim != 1
            or B.ndim != 2
            or B.shape[0] != len(c)
            or h.shape != c.shape
            or not np.all(np.isfinite(np.r_[c, h, B.ravel()]))
            or not np.all(h > 0)
            or np.any(np.count_nonzero(B, axis=1) > 1)
            or self.family not in LAWS
        ):
            raise ValueError("unsupported stochastic law")

    @property
    def cov(self):
        return (self.columns @ self.columns.T + np.diag(self.half**2)) / 3

    def shifted(self, shift):
        return Law(self.center + shift, self.columns, self.half, self.family)

    def project(self, idx):
        i = np.array(idx, int)
        B = self.columns[i, :]
        return Law(
            self.center[i], B[:, np.any(B != 0, axis=0)], self.half[i], self.family
        )

    def density(self, res):
        """log density of observation minus model response, rows last."""
        x = np.asarray(res, float) - self.center
        if x.shape[-1] != len(self.center):
            raise ValueError("bad residual")
        if self.family == "gaussian":
            C = self.cov
            L = np.linalg.cholesky(C)
            u = np.linalg.solve(L, x.reshape(-1, x.shape[-1]).T).T
            return (
                -0.5 * np.sum(u * u, axis=-1)
                - np.log(np.diag(L)).sum()
                - 0.5 * len(self.center) * np.log(2 * np.pi)
            ).reshape(x.shape[:-1])
        log = np.full(x.shape[:-1], -np.log(2 * self.half).sum())
        inactive = ~np.any(self.columns != 0, axis=1)
        good = np.all(np.abs(x[..., inactive]) <= self.half[inactive], axis=-1)
        for col in self.columns.T:
            use = col != 0
            if not use.any():
                continue
            a = (x[..., use] - self.half[use]) / col[use]
            b = (x[..., use] + self.half[use]) / col[use]
            lo = np.maximum(-1, np.max(np.minimum(a, b), axis=-1))
            hi = np.minimum(1, np.min(np.maximum(a, b), axis=-1))
            length = np.maximum(0, hi - lo) / 2
            good &= length > 0
            with np.errstate(divide="ignore"):
                log += np.log(length)
        return np.where(good, log, -np.inf)

    def quantile_width(self, alpha):
        if not 0 < alpha < 1:
            raise ValueError("invalid alpha")
        if self.family == "gaussian":
            return norm.isf(alpha / 2) * np.sqrt(np.diag(self.cov))
        a = np.maximum(np.sum(np.abs(self.columns), axis=1), self.half)
        b = np.minimum(np.sum(np.abs(self.columns), axis=1), self.half)
        # Central interval is a shortest interval for symmetric unimodal sum of uniforms.
        return np.where(
            alpha >= b / a, a * (1 - alpha), a + b - np.sqrt(4 * a * b * alpha)
        )

    def accepts(self, res, kind, phi=0.95):
        x = np.asarray(res, float) - self.center
        m = len(self.center)
        if not 0 < phi < 1 or m == 0:
            raise ValueError("invalid target or empty acquisition")
        if kind in ("sidak", "bonferroni"):
            alpha = 1 - phi ** (1 / m) if kind == "sidak" else (1 - phi) / m
            return np.all(np.abs(x) <= self.quantile_width(alpha) + 1e-12, axis=-1)
        if kind != "joint":
            raise ValueError("unknown threshold")
        if self.family == "gaussian":
            u = np.linalg.solve(np.linalg.cholesky(self.cov), x.reshape(-1, m).T).T
            return (np.sum(u * u, axis=-1) <= chi2.ppf(phi, m) + 1e-12).reshape(
                x.shape[:-1]
            )
        # Simultaneously retain a box in latent-residual coordinates of probability phi.
        t = phi ** (1 / (self.columns.shape[1] + m))
        half = t * self.half
        inactive = ~np.any(self.columns != 0, axis=1)
        good = np.all(np.abs(x[..., inactive]) <= half[inactive] + 1e-12, axis=-1)
        for col in self.columns.T:
            use = col != 0
            a = (x[..., use] - half[use]) / col[use]
            b = (x[..., use] + half[use]) / col[use]
            good &= (
                np.maximum(-t, np.max(np.minimum(a, b), axis=-1))
                <= np.minimum(t, np.min(np.maximum(a, b), axis=-1)) + 1e-12
            )
        return good


def law(n, profile, family, arm="matched"):
    if profile not in PROFILES or family not in LAWS or arm not in ARMS:
        raise ValueError("unknown law")
    e = beam.error(n, profile)
    k = len(e.center)
    c = np.array(
        [float(x + (a + b) / 2) for x, (a, b) in zip(e.center, e.residual, strict=True)]
    )
    h = np.array([float((b - a) / 2) for a, b in e.residual])
    B = np.array(e.columns, float).reshape(-1, k).T
    if arm == "naive":
        h = (
            h + np.abs(B).sum(axis=1)
            if family == "bounded"
            else np.sqrt(h * h + np.sum(B * B, axis=1))
        )
        B = np.empty((k, 0))
        c = np.zeros(k)
    return Law(c, B, h, family)


def support(n, profile, family, arm, idx):
    """Rational conditional support. Gaussian is NOT hard support."""
    e = beam.error(n, profile).project(idx)
    k = len(idx)
    if family == "bounded":
        if arm == "matched":
            return e
        bounds = e.margins()
        if arm == "outer":
            return Error((Q(0),) * k, (), bounds)
        if arm == "naive":
            return Error(
                (Q(0),) * k, (), tuple((-(b - a) / 2, (b - a) / 2) for a, b in bounds)
            )
    if family != "gaussian" or arm not in ARMS:
        raise ValueError("unknown support")
    l = law(n, profile, family, arm).project(idx)
    # Independent standard Gaussian coordinates, union bound on all active latents and residuals.
    t = norm.isf(0.05 / (2 * (k + l.columns.shape[1]))) / sqrt(3)

    def outward(x):
        return Q(ceil(float(x) * 10**12), 10**12)

    c = tuple(Q(str(round(float(x), 12))) for x in l.center)
    # Exact B3 coefficients multiplied by an outward common factor, preserving directions.
    if arm == "matched":
        f = outward(t)
        cols = tuple(tuple(x * f for x in v) for v in e.columns if any(v))
        R = tuple((-(b - a) / 2 * f, (b - a) / 2 * f) for a, b in e.residual)
    else:
        cols = ()
        R = tuple((-outward(x * t), outward(x * t)) for x in l.half)
    return Error(c, cols, R)


def exact_bounded_logdensity(error, res):
    """Uniform density convention on closed independent intervals; zero latent-volume is zero density."""
    if len(res) != len(error.center):
        raise ValueError("residual dimension")
    r = tuple(res)
    lo = [Q(-1)] * len(error.columns)
    hi = [Q(1)] * len(lo)
    logbase = 0.0
    for i, (x, c, (a, b)) in enumerate(
        zip(r, error.center, error.residual, strict=True)
    ):
        if b <= a:
            raise ValueError("singular residual law")
        logbase -= np.log(float(b - a))
        nz = [j for j, v in enumerate(error.columns) if v[i]]
        if len(nz) > 1:
            raise ValueError("not row sparse")
        if not nz:
            if not a <= x - c <= b:
                return -np.inf
        else:
            j = nz[0]
            v = error.columns[j][i]
            l, u = sorted(((x - c - b) / v, (x - c - a) / v))
            lo[j] = max(lo[j], l)
            hi[j] = min(hi[j], u)
    for l, u in zip(lo, hi, strict=True):
        if l >= u:
            return -np.inf
        logbase += np.log(float((u - l) / 2))
    return float(logbase)


def bounded_logdensity(law, res, error, exact_residual):
    """Fast numeric density, with rational fallback for boundary-sensitive rows.
    exact_residual(i) must return exact y-f for candidate i from the original experiment.
    """
    x = np.asarray(res, float) - law.center
    result = np.asarray(law.density(res)).copy()
    if x.ndim != 2:
        raise ValueError("population residual matrix required")
    near = np.zeros(len(x), bool)
    inactive = ~np.any(law.columns != 0, axis=1)
    if inactive.any():
        near |= np.any(
            np.abs(np.abs(x[:, inactive]) - law.half[inactive]) <= 1e-10, axis=1
        )
    for col in law.columns.T:
        use = col != 0
        if not use.any():
            continue
        a = (x[:, use] - law.half[use]) / col[use]
        b = (x[:, use] + law.half[use]) / col[use]
        l = np.maximum(-1, np.max(np.minimum(a, b), axis=1))
        u = np.minimum(1, np.min(np.maximum(a, b), axis=1))
        near |= np.abs(u - l) <= 1e-8
    for i in np.flatnonzero(near):
        result[i] = exact_bounded_logdensity(error, exact_residual(int(i)))
    return result, int(near.sum())
