"""Fast ``NeighborsAnalysis`` for JARVIS-Tools (tested with 2026.6).

JARVIS's radial, angular and dihedral distributions (the structural half of
the CFID descriptor) walk every atom pair of a supercell in Python, about
18 s for a 216-atom cell. Here the pair loop, the angle loop and the
dihedral loop run in Rust, operation for operation, so every array, the
``different_bond`` dict, the warnings and the histograms are identical.

NumPy's ``dot`` and ``norm`` on 3-vectors go through BLAS, which fuses
multiply-adds on modern x86-64 CPUs. The module checks at import which form
the running NumPy uses and reproduces it; if it recognises neither, the
upstream Python code is used.

* ``NeighborsAnalysis`` — subclass with the fast ``nbor_list``, ``ang_dist``
  and ``get_ddf``.
* ``install()`` / ``uninstall()`` — patch the upstream class, so ``CFID``,
  ``Atoms`` helpers and graph builders use it too.
"""
import numpy as np
from jarvis.analysis.structure import neighbors as _nb

from ._core import jarvis as _rs

__all__ = ["NeighborsAnalysis", "install", "uninstall"]

_Up = _nb.NeighborsAnalysis
_up = {k: _Up.__dict__[k] for k in ("nbor_list", "ang_dist", "get_ddf")}


def _detect_fma():
    rng = np.random.default_rng(12345)
    X, Y = rng.uniform(-9, 9, (64, 3)), rng.uniform(-9, 9, (64, 3))
    L = rng.uniform(-9, 9, (3, 3))

    fused = _fma3

    def plain(a, b):
        return ((0.0 + a[0] * b[0]) + a[1] * b[1]) + a[2] * b[2]

    def check(f):
        return all(np.dot(list(x), list(y)) == f(x, y) and np.linalg.norm(x) == np.sqrt(f(x, x)) and
                   all(np.dot(x, L)[c] == f(x, L[:, c]) for c in range(3)) for x, y in zip(X, Y))
    import math
    z = np.array([-0.0, -0.0, -0.0])
    if math.copysign(1.0, np.dot(list(z), [1.0, 1.0, 1.0])) < 0 or math.copysign(1.0, np.dot(z, np.eye(3))[0]) < 0:
        return None  # accumulator does not start at +0.0
    if check(plain):
        return False
    if check(fused):
        return True
    return None


def _fma3(a, b):
    from fractions import Fraction as F
    acc = float(F(a[0]) * F(b[0])) + 0.0
    acc = float(F(a[1]) * F(b[1]) + F(acc))
    return float(F(a[2]) * F(b[2]) + F(acc))


FMA = _detect_fma()


def _comb_table(symbols):
    names = list(dict.fromkeys(symbols.tolist()))
    idx = {s: k for k, s in enumerate(names)}
    keys, table = [], []
    for a in names:
        for b in names:
            comb = "_".join(sorted(str(a + "_" + b).split("_")))
            if comb not in keys:
                keys.append(comb)
            table.append(keys.index(comb))
    return [idx[s] for s in symbols.tolist()], len(names), table, keys


def nbor_list(self, rcut=10.0, c_size=12.0):
    """Drop-in ``NeighborsAnalysis.nbor_list``."""
    if FMA is None:
        return _up["nbor_list"](self, rcut, c_size)
    struct_info = self.get_structure_data(c_size)
    coords = np.ascontiguousarray(np.array(struct_info["coords"], dtype=np.float64))
    lat = np.ascontiguousarray(np.array(struct_info["lat"], dtype=np.float64))
    new_symbs = struct_info["new_symbs"]
    max_n = self.max_n
    if not (isinstance(max_n, int) and max_n >= 0 and coords.ndim == 2 and lat.shape == (3, 3)
            and isinstance(new_symbs, np.ndarray) and new_symbs.dtype.kind == "U"):
        return _up["nbor_list"](self, rcut, c_size)
    sym, nsym, table, keys = _comb_table(new_symbs)
    dist, nn_id, nn, bx, by, bz, diff, warn = _rs.nbor_list(coords, lat, sym, nsym, table, float(rcut), max_n, FMA)
    if warn is not None:
        self.nb_warn = "Very large nearest neighbors observed " + str(warn)
    return {"dist": dist, "nat": struct_info["nat"], "nn_id": nn_id, "nn": nn, "bondx": bx, "bondy": by,
            "bondz": bz, "different_bond": {keys[k]: list(np.array(v, dtype=np.float64)) for k, v in diff}}


def _arrays(nbor_info, need):
    try:
        out = {k: nbor_info[k] for k in need}
    except (KeyError, TypeError):
        return None
    for k in need:
        if k == "nat":
            continue
        v = out[k]
        if not isinstance(v, np.ndarray):
            return None
        want = np.int64 if k in ("nn", "nn_id") else np.float64
        if v.dtype != want:
            return None
        out[k] = np.ascontiguousarray(v)
    return out


def ang_dist(self, nbor_info={}, plot=False):  # noqa: B006 - upstream signature
    """Drop-in ``NeighborsAnalysis.ang_dist``."""
    a = _arrays(nbor_info, ("nat", "dist", "nn", "bondx", "bondy", "bondz"))
    if a is None:
        return _up["ang_dist"](self, nbor_info, plot)
    angs, norm = _rs.ang_dist(int(a["nat"]), a["dist"], a["nn"], a["bondx"], a["bondy"], a["bondz"])
    return np.histogram(angs, weights=norm, bins=np.arange(1, 181.0, 1), density=False)


def get_ddf(self, plot=False):
    """Drop-in ``NeighborsAnalysis.get_ddf``."""
    if FMA is None or plot:
        return _up["get_ddf"](self, plot)
    nbor_info = self.nbor_list(rcut=self.rcut1)
    a = _arrays(nbor_info, ("nat", "nn_id", "nn", "bondx", "bondy", "bondz"))
    if a is None:
        return _up["get_ddf"](self, plot)
    dih, norm = _rs.ddf(int(a["nat"]), a["nn_id"], a["nn"], a["bondx"], a["bondy"], a["bondz"], FMA)
    return np.histogram(dih, weights=norm, bins=np.arange(1, 181.0, 1), density=False)


class NeighborsAnalysis(_Up):
    __doc__ = _Up.__doc__
    nbor_list = nbor_list
    ang_dist = ang_dist
    get_ddf = get_ddf


def install():
    for k, f in (("nbor_list", nbor_list), ("ang_dist", ang_dist), ("get_ddf", get_ddf)):
        setattr(_Up, k, f)


def uninstall():
    for k, f in _up.items():
        setattr(_Up, k, f)
