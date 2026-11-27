"""chem_rs.chemotools against chemotools (round-off tolerance)."""
import numpy as np
import pytest

pytest.importorskip("chemotools")
from chemotools import baseline as bl, smooth as sm  # noqa: E402
from sklearn.base import clone  # noqa: E402

from chem_rs import chemotools as rc  # noqa: E402


def spectra(seed, n=12, m=600):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 1, m)
    X = []
    for _ in range(n):
        base = rng.uniform(-2, 2) + rng.uniform(-3, 3) * x + rng.uniform(-2, 2) * x ** 2 + 0.5 * np.sin(rng.uniform(1, 6) * x)
        peaks = sum(rng.uniform(0.5, 5) * np.exp(-((x - rng.uniform(0, 1)) / rng.uniform(0.003, 0.03)) ** 2) for _ in range(8))
        X.append(base + peaks + rng.normal(0, 0.02, m))
    return np.array(X)


def close(a, b, rtol=1e-8):
    scale = max(1.0, np.abs(b).max())
    np.testing.assert_allclose(a, b, rtol=0, atol=rtol * scale)


CASES = [
    ("AsLs", dict()), ("AsLs", dict(lam=1e6, penalty=0.001)), ("AsLs", dict(lam=10.0, nr_iterations=5)),
    ("AirPls", dict()), ("AirPls", dict(lam=1e2, nr_iterations=30, max_iter_after_warmstart=5)),
    # lam=1e7: cond(A) ~ 1e8, so *any* two correct solvers differ by ~1e-10 per solve (both LAPACK and the Rust
    # solver are ~2-4e-10 from an 80-bit reference), and AirPLS' exponential reweighting amplifies that over
    # ~70 iterations. Looser bound for this ill-conditioned case only.
    ("AirPls", dict(lam=1e7), 1e-3),
    ("ArPls", dict()), ("ArPls", dict(lam=1e3, ratio=1e-4)), ("ArPls", dict(lam=1e6, ratio=0.1, nr_iterations=3)),
]


@pytest.mark.parametrize("case", CASES, ids=lambda c: f"{c[0]}-{c[1]}")
@pytest.mark.parametrize("seed", range(3))
def test_baselines(case, seed):
    name, kw, tol = (*case, 1e-8)[:3]
    X = spectra(seed)
    up, fast = getattr(bl, name)(**kw), getattr(rc, name)(**kw)
    a, b = fast.fit_transform(X), up.fit_transform(X)
    close(a, b, tol)
    close(fast.w_init_ / max(1.0, np.abs(up.w_init_).max()), up.w_init_ / max(1.0, np.abs(up.w_init_).max()), tol)
    X2 = spectra(seed + 100, n=5)
    close(fast.transform(X2), up.transform(X2), tol)


@pytest.mark.parametrize("m", [1, 2, 3, 4, 5, 6, 9, 50])
@pytest.mark.parametrize("name", ["AsLs", "AirPls", "ArPls"])
def test_tiny(name, m):
    X = spectra(7, n=3, m=max(m, 1))
    up, fast = getattr(bl, name)(lam=100.0), getattr(rc, name)(lam=100.0)
    try:
        b = up.fit_transform(X)
    except Exception as e:  # noqa: BLE001
        with pytest.raises(type(e)):
            fast.fit_transform(X)
        return
    close(fast.fit_transform(X), b)


@pytest.mark.parametrize("kw", [dict(), dict(lam=1.0), dict(lam=1e8), dict(weights=np.r_[np.ones(300), np.full(300, 0.1)])])
def test_whittaker(kw):
    X = spectra(3)
    close(rc.WhittakerSmooth(**kw).fit_transform(X), sm.WhittakerSmooth(**kw).fit_transform(X), 1e-7)


def test_sparse_and_njobs():
    X = spectra(4)
    for name in ["AsLs", "AirPls", "ArPls"]:
        kw = dict(solver_type="sparse")
        close(getattr(rc, name)(**kw).fit_transform(X), getattr(bl, name)(**kw).fit_transform(X))
        kw = dict(n_jobs=2)
        close(getattr(rc, name)(**kw).fit_transform(X), getattr(bl, name)(**kw).fit_transform(X))


def test_sklearn_contract():
    est = rc.ArPls(lam=123.0, ratio=0.05)
    assert est.get_params()["lam"] == 123.0 and est.get_params()["ratio"] == 0.05
    c = clone(est)
    assert type(c) is rc.ArPls and c.get_params() == est.get_params()


def test_install():
    rc.install()
    try:
        assert bl.AirPls is rc.AirPls and sm.WhittakerSmooth is rc.WhittakerSmooth
    finally:
        rc.uninstall()
    assert bl.AirPls is rc._up["AirPls"]
