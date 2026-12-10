"""chem_rs.nmrsim against nmrsim's dense second-order solver."""
import numpy as np
import pytest

nmrsim = pytest.importorskip("nmrsim")
from nmrsim.qm import qm_spinsystem as up  # noqa: E402

from chem_rs import nmrsim as rn  # noqa: E402


def system(rng, n, sym=True, diag=False):
    v = rng.uniform(50, 1200, n)
    J = rng.uniform(-20, 20, (n, n))
    if sym:
        J = (J + J.T) / 2
    if not diag:
        np.fill_diagonal(J, 0)
    return v, J


def same(a, b, tol=1e-9):
    a, b = np.asarray(a, float).reshape(-1, 2), np.asarray(b, float).reshape(-1, 2)
    assert a.shape == b.shape
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol * max(1.0, np.abs(b).max()))


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6, 7])
@pytest.mark.parametrize("seed", range(4))
def test_random(n, seed):
    rng = np.random.default_rng(100 * n + seed)
    v, J = system(rng, n, sym=seed != 3, diag=seed == 2)
    for kw in [dict(), dict(normalize=False), dict(cutoff=1e-6)]:
        a = rn.qm_spinsystem(v, J, **kw)
        b = up(v, J, sparse=False, **kw)
        assert type(a) is type(b)
        same(a, b)


def spectrum(pl, grid):
    pl = np.asarray(pl, float).reshape(-1, 2)
    return sum(i * 1.0 / (1 + ((grid - f) / 0.3) ** 2) for f, i in pl)


@pytest.mark.parametrize("v,J", [
    ([400, 400], [[0, 7], [7, 0]]),                                   # A2: degenerate
    ([100, 100, 100, 300, 300], np.pad(np.full((3, 2), 7.0), ((0, 2), (3, 0)))),  # A3X2 ethyl-like
    ([430, 265, 450], [[0, 7, 15], [7, 0, 1.5], [15, 1.5, 0]]),        # ABX
])
def test_degenerate_spectrum(v, J):
    J = np.asarray(J, float)
    J = np.maximum(J, J.T)
    grid = np.linspace(0, 1500, 6001)
    # With no intensity cutoff the spectra must agree to round-off.
    a, b = spectrum(rn.qm_spinsystem(v, J, cutoff=0), grid), spectrum(up(v, J, sparse=False, cutoff=0), grid)
    np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-12 * b.max())
    # With the default cutoff, upstream's full-matrix eigh splits *degenerate*
    # transitions in an arbitrary (LAPACK-dependent) basis, so a few slivers
    # near the 0.001 threshold are kept or dropped differently.  chem_rs
    # diagonalises per Fz block, which gives the canonical split.  Bound: 1e-5.
    a, b = spectrum(rn.qm_spinsystem(v, J), grid), spectrum(up(v, J, sparse=False), grid)
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-5 * b.max())


def test_install_spinsystem():
    from nmrsim import SpinSystem
    v, J = system(np.random.default_rng(9), 5)
    from nmrsim.qm import qm_spinsystem as _q
    ref = _q(v, J, sparse=False)
    rn.install()
    try:
        got = SpinSystem(v, J, sparse=False).peaklist() if 'sparse' in SpinSystem.__init__.__code__.co_varnames else SpinSystem(v, J).peaklist()
    finally:
        rn.uninstall()
    same(got, ref)


def test_batch():
    rng = np.random.default_rng(4)
    systems = [system(rng, int(rng.integers(2, 7))) for _ in range(30)]
    for (v, J), pl in zip(systems, rn.qm_spinsystem_batch(systems)):
        same(pl, up(v, J, sparse=False))


def test_upstream_calling_conventions():
    v, J = system(np.random.default_rng(3), 3)
    expected = up(freqs=v, couplings=J, normalize=False, sparse=False)
    same(rn.qm_spinsystem(v, J, False, sparse=False), expected)
    same(rn.qm_spinsystem(freqs=v, couplings=J, normalize=False, sparse=False), expected)
    same(rn.qm_spinsystem(v=v, J=J, normalize=False, sparse=False), expected)
