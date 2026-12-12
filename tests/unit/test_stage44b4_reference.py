from fractions import Fraction as Q
import numpy as np
import pytest
from research.stage44b4 import laws, population, methods, metrics, independent
from research.stage44b4.reference_controls import analytic, populations
from research.stage44b3.joint import Error


def test_reference_analytic():
    assert analytic() > 500


def test_exact_population():
    assert populations() > 6000


@pytest.mark.parametrize("n", [2, 3, 4])
@pytest.mark.parametrize("profile", laws.PROFILES)
@pytest.mark.parametrize("family", laws.LAWS)
def test_law_and_rm(n, profile, family):
    ep = next(population.draw(n, profile, family))
    idx = independent.fe.expected_rows(n, "force_all")
    y = np.array([float(Q(ep["observed"][i])) for i in idx])
    l = laws.law(n, profile, family).project(idx)
    out, evals = population.continuous_rm(n, idx, y, l)
    assert len(out) == n + 1 and evals > 0
    g = population.grid(n, 5)
    res = y - g["values"][:, list(idx)] - l.center
    ss = np.einsum("ni,ij,nj->n", res, np.linalg.inv(l.cov), res)
    assert min(a[1] for a in out) <= ss.min() + 1e-6
    for row in out:
        assert row[3] <= row[4]


@pytest.mark.parametrize("arm", ["matched", "naive", "outer"])
def test_exact_support(arm):
    e = laws.support(3, "common", "bounded", arm, (0, 1, 4, 7))
    r = independent.error_rows(3, "common", "bounded", arm, (0, 1, 4, 7))
    assert e.margins() == independent.old.marginals(r)
    assert independent.contains_error(r, tuple((a + b) / 2 for a, b in e.margins()))


def test_boundary_exact():
    e = Error((Q(0),), (), ((Q(-1, 3), Q(1, 3)),))
    l = laws.Law(np.array([0.0]), np.empty((1, 0)), np.array([1 / 3]), "bounded")
    v, k = laws.bounded_logdensity(
        l, np.array([[1 / 3 + 1e-15]]), e, lambda i: (Q(1, 3),)
    )
    assert np.isfinite(v[0]) and k == 1


def test_class_probability_normalized():
    p = np.array([0.5, 0.25, 0.25])
    w = methods.posterior(np.array([-100.0, 0.0, 0.0]), p)
    assert w is not None and np.isclose(w.sum(), 1)
    assert methods.decision(float(w[0]), float(w[1:].sum())) == (1, 1)


def test_wilson():
    assert metrics.wilson(0, 0) is None
    assert metrics.wilson(0, 10)[0] == 0
    assert metrics.wilson(10, 10)[1] == 1


def test_bad_law():
    with pytest.raises(ValueError):
        laws.Law(np.array([0.0]), np.array([[1.0, 1.0]]), np.array([1.0]), "bounded")
    with pytest.raises(ValueError):
        laws.Law(np.array([0.0]), np.empty((1, 0)), np.array([0.0]), "bounded")
