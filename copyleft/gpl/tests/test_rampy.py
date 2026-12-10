"""chem_rs_gpl.rampy against RamPy's baselines (to round-off)."""
import sys
import warnings

import numpy as np
import pytest

rampy = pytest.importorskip("rampy")
bl, fl = sys.modules["rampy.baseline"], sys.modules["rampy.filters"]
from chem_rs_gpl import rampy as rr  # noqa: E402


def spec(n, seed):
    r = np.random.default_rng(seed)
    x = np.linspace(100, 2000, n)
    y = sum(r.uniform(1, 10) * np.exp(-((x - r.uniform(200, 1900)) / r.uniform(10, 80)) ** 2) for _ in range(5))
    y = y + r.uniform(0, 2e-3) * x + 0.5 * np.sin(x / r.uniform(200, 600)) + r.normal(0, 0.05, n)
    return x, y


def close(a, b, y, tol=1e-9):
    """Both solvers carry round-off of about cond(A) * eps; with lam = 1e7, or with a third
    of the weights zero, cond(A) reaches 1e8-1e9, and SuperLU's own error against an
    iteratively refined solution is then ~1e-8 (checked), so those cases use 1e-6."""
    assert a.shape == b.shape and a.dtype == b.dtype
    np.testing.assert_allclose(a, b, rtol=0, atol=tol * max(1.0, np.abs(y).max()))


CASES = [(n, s) for n in (3, 4, 10, 57, 300, 1500) for s in (1, 2)]


@pytest.mark.parametrize("n,seed", CASES)
@pytest.mark.parametrize("lam,p,niter", [(1e5, 0.01, 10), (1e2, 0.05, 5), (1e7, 0.001, 20)])
def test_als(n, seed, lam, p, niter):
    _, y = spec(n, seed)
    close(rr.als_baseline(y, lam, p, niter), bl.als_baseline(y, lam, p, niter), y, 1e-6 if lam > 1e6 else 1e-9)


@pytest.mark.parametrize("n,seed", CASES[4:])
@pytest.mark.parametrize("lam,ratio", [(1e5, 0.01), (1e3, 0.05), (1e6, 0.001)])
def test_arpls(n, seed, lam, ratio):
    _, y = spec(n, seed)
    close(rr.arPLS_baseline(y, lam, ratio), bl.arPLS_baseline(y, lam, ratio), y)


@pytest.mark.parametrize("y", [np.zeros(32), np.full(32, 2.5), np.array([1.0, 2.0])])
def test_arpls_short_or_flat_signal(y):
    np.testing.assert_array_equal(rr.arPLS_baseline(y, 1e5, 0.01), y)


@pytest.mark.parametrize("ratio", [0.0, -1.0, np.nan, np.inf])
def test_arpls_rejects_invalid_convergence_threshold(ratio):
    with pytest.raises(ValueError, match="finite and positive"):
        rr.arPLS_baseline(np.arange(10), 1e5, ratio)


@pytest.mark.parametrize("n,seed", CASES[4:])
@pytest.mark.parametrize("niter,lam,eta,ratio", [(100, 1e5, 0.5, 0.001), (20, 1e3, 0.2, 0.01), (50, 1e6, 0.8, 1e-4)])
def test_drpls(n, seed, niter, lam, eta, ratio):
    _, y = spec(n, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a, b = rr.drPLS_baseline(y, niter, lam, eta, ratio), bl.drPLS_baseline(y, niter, lam, eta, ratio)
    close(a, b, y)


@pytest.mark.parametrize("n,seed", CASES)
def test_whittaker(n, seed):
    _, y = spec(n, seed)
    close(rr.whittaker(y), fl.whittaker(y), y)
    close(rr.whittaker(y, Lambda=10.0), fl.whittaker(y, Lambda=10.0), y)
    w = np.ones(n)
    w[n // 3: 2 * n // 3] = 0
    close(rr.whittaker(y, weights=w, Lambda=1e4), fl.whittaker(y, weights=w, Lambda=1e4), y, 1e-6)


def test_singular_falls_back():
    _, y = spec(50, 3)
    w = np.zeros(50)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a, b = rr.whittaker(y, weights=w), fl.whittaker(y, weights=w)
    np.testing.assert_array_equal(np.isnan(a), np.isnan(b))


def test_whittaker_preserves_complex_signal():
    _, y = spec(40, 3)
    y = y + 1j * y[::-1]
    close(rr.whittaker(y), fl.whittaker(y), y)


def test_install_updates_public_module_aliases():
    names = ("als_baseline", "arPLS_baseline", "drPLS_baseline", "whittaker")
    originals = {name: getattr(rampy, name) for name in names}
    rr.install()
    try:
        for name in names:
            assert getattr(rampy, name) is getattr(rr, name)
    finally:
        rr.uninstall()
    for name in names:
        assert getattr(rampy, name) is originals[name]


@pytest.mark.parametrize("method,kw", [("als", {}), ("arPLS", {}), ("drPLS", {}), ("whittaker", {}),
                                       ("als", {"lam": 1e4, "p": 0.05}), ("whittaker", {"lam": 1e3})])
def test_through_rampy_baseline(method, kw):
    x, y = spec(800, 7)
    roi = np.array([[100, 300], [1200, 1400], [1800, 2000]])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ref = rampy.baseline(x, y, roi=roi, method=method, **kw)
        rr.install()
        try:
            got = rampy.baseline(x, y, roi=roi, method=method, **kw)
        finally:
            rr.uninstall()
    for a, b in zip(got, ref):
        close(a, b, y)
    assert bl.als_baseline is rr._up["als_baseline"] and rampy.whittaker is rr._up["whittaker"]
