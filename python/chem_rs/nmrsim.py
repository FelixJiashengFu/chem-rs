"""Second-order NMR simulation for ``nmrsim`` (tested with nmrsim 0.7.1).

``nmrsim.qm.qm_spinsystem`` builds the full 2^n x 2^n complex Hamiltonian
with Kronecker products and diagonalises it as one matrix. Here the
Hamiltonian is assembled directly in each total-Fz block (it is block
diagonal there) and the blocks are diagonalised separately in Rust, which
is far less work: for 8 spins the largest block is 70 x 70 instead of
256 x 256. The peak list has nmrsim's order and normalisation.

Eigenvectors come from a different LAPACK-free solver, so values agree with
nmrsim to ~1e-9 relative rather than bit for bit; where energy levels are
exactly degenerate the split of intensity between coincident lines is not
unique (for nmrsim either), but the spectrum is the same.

* ``qm_spinsystem(v, J, normalize=True, cutoff=0.001)`` — drop-in.
* ``qm_spinsystem_batch(systems, ...)`` — many systems in parallel (new).
* ``install()`` / ``uninstall()`` — make nmrsim's ``SpinSystem`` and
  ``discrete`` functions use it.
"""
import numpy as np
from nmrsim import _classes as _cls
from nmrsim import qm as _qm
from nmrsim.math import normalize_peaklist

from ._core import nmrsim as _rs

__all__ = ["qm_spinsystem", "qm_spinsystem_batch", "install", "uninstall"]

_upstream = _qm.qm_spinsystem
_MISSING = object()


def _args(v, J):
    v = [float(x) for x in v]
    J = np.asarray(J, dtype=float)
    if J.shape != (len(v), len(v)) or len(v) > 16 or len(v) == 0:
        return None
    return v, J.tolist()


def qm_spinsystem(v=_MISSING, J=_MISSING, normalize=True, *args, cache=None, sparse=None, cutoff=0.001, **kwargs):
    """Drop-in for ``nmrsim.qm.qm_spinsystem`` (returns the same kind of object:
    a list of (frequency, intensity) when normalised, else an array)."""
    if "freqs" in kwargs:
        if v is not _MISSING:
            raise TypeError("qm_spinsystem got multiple values for frequencies")
        v = kwargs.pop("freqs")
    if "couplings" in kwargs:
        if J is not _MISSING:
            raise TypeError("qm_spinsystem got multiple values for couplings")
        J = kwargs.pop("couplings")
    if v is _MISSING or J is _MISSING:
        raise TypeError("qm_spinsystem requires frequencies and couplings")
    a = _args(v, J) if not args and not kwargs else None
    if a is None:
        kw = dict(kwargs, cutoff=cutoff)
        if cache is not None:
            kw["cache"] = cache
        if sparse is not None:
            kw["sparse"] = sparse
        return _upstream(v, J, normalize, *args, **kw)
    pl = _rs.peaklist(a[0], a[1], float(cutoff))
    arr = np.array(pl, dtype=float).reshape(-1, 2)
    if normalize:
        return normalize_peaklist(arr, len(a[0]))
    return arr


def qm_spinsystem_batch(systems, normalize=True, cutoff=0.001):
    """List of peak lists for [(v, J), ...], computed on all cores."""
    prepared = [_args(v, J) for v, J in systems]
    if any(p is None for p in prepared):
        raise ValueError("each system needs n frequencies and an n x n coupling matrix (1 <= n <= 16)")
    out = []
    for (v, _), pl in zip(prepared, _rs.peaklist_batch(prepared, float(cutoff))):
        arr = np.array(pl, dtype=float).reshape(-1, 2)
        out.append(normalize_peaklist(arr, len(v)) if normalize else arr)
    return out


def install():
    _qm.qm_spinsystem = qm_spinsystem
    _cls.qm_spinsystem = qm_spinsystem


def uninstall():
    _qm.qm_spinsystem = _upstream
    _cls.qm_spinsystem = _upstream
