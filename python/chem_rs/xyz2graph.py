"""Linear-time bond detection for ``xyz2graph`` (tested with 3.5).

xyz2graph builds the full n × n distance matrix to find bonds, which costs
O(n²) time and memory (about 100 ms for 1,000 atoms, and gigabytes past
10,000). ``install()`` replaces ``MolGraph._generate_bonds`` with a Rust
cell-list search that evaluates each candidate pair with the same
floating-point expression, so it finds exactly the same bonds in the same
order.

* ``bonds(xyz, radii)`` (new) — the bonded index pairs as two NumPy arrays.
* ``install()`` / ``uninstall()`` — patch ``xyz2graph.MolGraph``.
"""
import numpy as np
from xyz2graph import graph as _g

from ._core import xyz2graph as _rs

__all__ = ["bonds", "install", "uninstall"]

_up = {"_generate_bonds": _g.MolGraph._generate_bonds}


def bonds(xyz, radii):
    """Pairs (i, j), i < j, with ``0.1 < d_ij < 1.3 (r_i + r_j)``, in row-major order."""
    X = np.ascontiguousarray(np.asarray(xyz, dtype=np.float64).reshape(-1, 3))
    r = np.ascontiguousarray(np.asarray(radii, dtype=np.float64).ravel())
    if len(r) != len(X):
        raise ValueError("xyz and radii have different lengths")
    if not (np.isfinite(X).all() and np.isfinite(r).all()):
        d = np.sqrt(np.einsum("ijk,ijk->ij", X[:, None] - X, X[:, None] - X))
        i, j = np.nonzero(np.logical_and(0.1 < d, (r[:, None] + r) * 1.3 > d))
        k = i < j
        return i[k], j[k]
    return _rs.bonds(X, r)


def _generate_bonds(self):
    """Drop-in ``MolGraph._generate_bonds``."""
    try:
        X = np.array(self.xyz, dtype=np.float64)
        r = np.array(self.atomic_radii, dtype=np.float64)
        ok = X.ndim == 2 and X.shape[1:] == (3,) and r.shape == (len(X),) and len(X) > 0 \
            and np.isfinite(X).all() and np.isfinite(r).all()
    except (TypeError, ValueError):
        ok = False
    if not ok:
        return _up["_generate_bonds"](self)
    self.bonds.clear()
    atoms, Bond = self.atoms, _g.Bond
    i, j = _rs.bonds(X, r)
    self.bonds.extend(Bond(atoms[a], atoms[b]) for a, b in zip(i.tolist(), j.tolist()))


def install():
    _g.MolGraph._generate_bonds = _generate_bonds


def uninstall():
    _g.MolGraph._generate_bonds = _up["_generate_bonds"]
