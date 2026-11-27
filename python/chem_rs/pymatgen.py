"""Faster pieces of pymatgen (tested with 2026.10).

* ``get_unique_families(hkls)`` — drop-in for
  ``pymatgen.analysis.diffraction.core.get_unique_families``. Upstream
  compares every reflection with every family found so far (``np.sort`` of
  ``np.abs`` per pair), which is most of an XRD or neutron pattern's run
  time. Being a permutation of each other is an equivalence (equal sorted
  absolute indices), so one dictionary lookup per reflection gives the same
  families, in the same order, with the same representative and multiplicity.
  No Rust is needed for this.
* ``install()`` / ``uninstall()`` — patch the XRD and neutron calculators.
"""
from pymatgen.analysis.diffraction import core as _core

__all__ = ["get_unique_families", "install", "uninstall"]

_up = {"get_unique_families": _core.get_unique_families}


def _mods():
    from pymatgen.analysis.diffraction import neutron, xrd
    return (_core, xrd, neutron)


def get_unique_families(hkls):
    """Drop-in ``get_unique_families``: {representative hkl: multiplicity}."""
    hkls = list(hkls)
    if not all(type(h) is tuple for h in hkls) or len({len(h) for h in hkls}) > 1 or \
            not all(type(x) is int for h in hkls for x in h):
        return _up["get_unique_families"](hkls)
    unique = {}
    for h in hkls:
        key = tuple(sorted(abs(x) for x in h))
        fam = unique.get(key)
        if fam is None:
            unique[key] = [h]
        else:
            fam.append(h)
    return {max(v): len(v) for v in unique.values()}


get_unique_families.__doc__ = _up["get_unique_families"].__doc__


def install():
    for m in _mods():
        m.get_unique_families = get_unique_families


def uninstall():
    for m in _mods():
        m.get_unique_families = _up["get_unique_families"]
