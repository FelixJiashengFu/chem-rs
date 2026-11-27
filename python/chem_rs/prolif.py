"""Faster van der Waals contact detection for ProLIF (tested with 2.2).

``VdWContact.detect`` loops over every ligand-atom × residue-atom pair in
Python with one RDKit ``Point3D.Distance`` call each; it is about half of a
default fingerprint run. Here the distances of a residue pair are computed
at once with NumPy in RDKit's own order, ``sqrt((dx*dx + dy*dy) + dz*dz)``,
and the contacts are yielded in the same order with the same metadata, so
fingerprints are identical. No Rust is needed for this.

* ``install()`` / ``uninstall()`` — patch ``prolif.interactions.VdWContact``.
"""
import numpy as np
from prolif.interactions import interactions as _ia

__all__ = ["install", "uninstall"]

_V = _ia.VdWContact
_up = {"detect": _V.__dict__["detect"]}


def _radii(self, la_syms, ra_syms):
    cache = self._vdw_cache
    out = {}
    for a in dict.fromkeys(la_syms):
        for b in dict.fromkeys(ra_syms):
            key = frozenset((a, b))
            if key not in cache:
                if a not in self.vdwradii or b not in self.vdwradii:
                    return None
                cache[key] = self._get_radii_sum(a, b) + self.tolerance
            out[(a, b)] = cache[key]
    return out


def detect(self, ligand, residue):
    """Drop-in ``VdWContact.detect``."""
    la_syms = [a.GetSymbol() for a in ligand.GetAtoms()]
    ra_syms = [a.GetSymbol() for a in residue.GetAtoms()]
    vdw = _radii(self, la_syms, ra_syms) if la_syms and ra_syms else None
    if vdw is None:
        yield from _up["detect"](self, ligand, residue)
        return
    L = ligand.GetConformer().GetPositions()
    R = residue.GetConformer().GetPositions()
    d = L[:, None, :] - R[None, :, :]
    dist = np.sqrt((d[..., 0] * d[..., 0] + d[..., 1] * d[..., 1]) + d[..., 2] * d[..., 2])
    li = {s: k for k, s in enumerate(dict.fromkeys(la_syms))}
    ri = {s: k for k, s in enumerate(dict.fromkeys(ra_syms))}
    table = np.array([[vdw[(a, b)] for b in ri] for a in li])
    thr = table[np.array([li[s] for s in la_syms])[:, None], np.array([ri[s] for s in ra_syms])[None, :]]
    for i, j in zip(*np.nonzero(dist <= thr)):
        yield self.metadata(ligand, residue, (int(i),), (int(j),), distance=float(dist[i, j]))


detect.__doc__ = _up["detect"].__doc__


def install():
    _V.detect = detect


def uninstall():
    _V.detect = _up["detect"]
