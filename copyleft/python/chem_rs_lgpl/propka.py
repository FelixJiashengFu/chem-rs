"""Rust kernels for PROPKA's desolvation and backbone determinant search.

* ``radial_volume_desolvation``: PROPKA walks every heavy atom of the protein
  for every titratable group (and rebuilds the heavy-atom list each time).
  Atom arrays are built once per conformation calculation and the loop
  runs in Rust with PROPKA's distance formula and summation order.
* ``set_backbone_determinants``: PROPKA computes the smallest distance between
  every titratable group and every backbone group. Pairs whose smallest
  distance exceeds every backbone hydrogen-bond cutoff contribute nothing, so
  they are ruled out in Rust first; the remaining pairs run PROPKA's own code.

``install()`` patches PROPKA (``propka.energy``, ``propka.version``,
``propka.determinants``, ``propka.conformation_container``).
"""
import math
from contextvars import ContextVar
from functools import wraps

import numpy as np
import propka.calculations as _calc
import propka.conformation_container as _cc
import propka.determinants as _det
import propka.energy as _en
import propka.version as _ver

from ._core import propka as _rs

__all__ = ["radial_volume_desolvation", "set_backbone_determinants", "install", "uninstall"]

_up = {"radial_volume_desolvation": _en.radial_volume_desolvation,
       "set_backbone_determinants": _det.set_backbone_determinants}
_calculate_pka = _cc.ConformationContainer.calculate_pka
_active_conformation = ContextVar("chem_rs_lgpl_propka_conformation", default=None)


@wraps(_calculate_pka)
def _calculate_pka_with_cache(self, version, options):
    token = _active_conformation.set((self, {}))
    try:
        return _calculate_pka(self, version, options)
    finally:
        _active_conformation.reset(token)


def _arrays(container, parameters):
    heavy = container.get_non_hydrogen_atoms()
    chains = {}
    vdw = parameters.VanDerWaalsVolume
    try:
        xyz = np.array([[a.x, a.y, a.z] for a in heavy], dtype=float).reshape(-1, 3)
        res = [int(a.res_num) for a in heavy]
        if any(r != a.res_num for r, a in zip(res, heavy)):
            raise TypeError
        chain = [chains.setdefault(a.chain_id, len(chains)) for a in heavy]
        dvol = [float(vdw["C4"] if (a.element == "C" and a.name not in ["CA", "C"]) else vdw.get(a.element, 1.0))
                for a in heavy]
    except (TypeError, ValueError, KeyError, OverflowError):
        return None
    return xyz, res, chain, dvol, chains


def radial_volume_desolvation(parameters, group):
    ga = group.atom
    container = ga.conformation_container
    assert container is not None
    active = _active_conformation.get()
    if active is not None and active[0] is container:
        cache = active[1]
        key = id(parameters)
        if key not in cache:
            cache[key] = (parameters, _arrays(container, parameters))
        arr = cache[key][1]
    else:
        arr = _arrays(container, parameters)
    if arr is None or not isinstance(ga.res_num, int):
        return _up["radial_volume_desolvation"](parameters, group)
    xyz, res, chain, dvol, chains = arr
    volume, num = _rs.desolvation(xyz, res, chain, dvol, (float(group.x), float(group.y), float(group.z)),
                                  ga.res_num, chains.get(ga.chain_id, -1),
                                  float(parameters.desolv_cutoff_squared), float(parameters.buried_cutoff_squared),
                                  float(_en.MIN_DISTANCE_4TH))
    group.num_volume = num
    group.buried = _en.calculate_weight(parameters, group.num_volume)
    scale_factor = _en.calculate_scale_factor(parameters, group.buried)
    volume_after_allowance = max(0.00, volume - parameters.desolvationAllowance)
    group.energy_volume = group.charge * parameters.desolvationPrefactor * volume_after_allowance * scale_factor


def _xyz(atoms):
    return np.array([[a.x, a.y, a.z] for a in atoms], dtype=float).reshape(-1, 3)


def set_backbone_determinants(titratable_groups, backbone_groups, version):
    p = version.parameters
    if type(version).get_backbone_hydrogen_bond_parameters is not _ver.VersionA.get_backbone_hydrogen_bond_parameters:
        return _up["set_backbone_determinants"](titratable_groups, backbone_groups, version)
    try:
        cuts = [float(v[2]) for d in (p.backbone_CO_hydrogen_bond, p.backbone_NH_hydrogen_bond) for v in d.values()]
    except (TypeError, ValueError, IndexError):
        return _up["set_backbone_determinants"](titratable_groups, backbone_groups, version)
    if not cuts or not all(math.isfinite(c) for c in cuts):
        return _up["set_backbone_determinants"](titratable_groups, backbone_groups, version)
    cut2 = (max(cuts) * (1 + 1e-9)) ** 2
    backbone_groups = list(backbone_groups)
    # Each backbone group offers acid or base interaction atoms, depending on the titratable group.
    sets = {}
    for flag in (False, True):
        lists = [(g.interaction_atoms_for_bases if flag else g.interaction_atoms_for_acids) for g in backbone_groups]
        start = np.concatenate([[0], np.cumsum([len(x) for x in lists])]).astype(np.int64)
        flat = [a for x in lists for a in x]
        sets[flag] = (_xyz(flat), [int(s) for s in start])
    pids = np.array([id(g.parameters) for g in backbone_groups], dtype=np.int64)
    params = {id(g.parameters): g.parameters for g in backbone_groups}
    for titratable_group in titratable_groups:
        t_atoms = titratable_group.interaction_atoms_for_acids
        if not t_atoms:
            continue
        rtype = titratable_group.residue_type
        flag = np.zeros(len(backbone_groups), dtype=bool)
        for pid, par in params.items():
            if rtype in par.base_list:
                flag[pids == pid] = True
        t_xyz = _xyz(t_atoms)
        dk = np.empty(len(backbone_groups))
        for f in (False, True):
            sel = flag == f
            if sel.any():
                dk[sel] = _rs.min_sq(sets[f][0], sets[f][1], t_xyz)[sel]
        keep = ~((dk > cut2) & (dk < _calc.MAX_DISTANCE))
        candidates = [backbone_groups[k] for k in np.flatnonzero(keep)]
        _up["set_backbone_determinants"]([titratable_group], candidates, version)


def install():
    _en.radial_volume_desolvation = _ver.radial_volume_desolvation = radial_volume_desolvation
    _det.set_backbone_determinants = _cc.set_backbone_determinants = set_backbone_determinants
    _cc.ConformationContainer.calculate_pka = _calculate_pka_with_cache


def uninstall():
    _en.radial_volume_desolvation = _ver.radial_volume_desolvation = _up["radial_volume_desolvation"]
    _det.set_backbone_determinants = _cc.set_backbone_determinants = _up["set_backbone_determinants"]
    _cc.ConformationContainer.calculate_pka = _calculate_pka
