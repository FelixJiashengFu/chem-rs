"""Rust aromaticity perception for ``pysmiles`` (tested with pysmiles 2.1.1,
networkx 3.x).

``pysmiles.read_smiles`` spends ~80 % of its time in
``correct_aromatic_rings``: a weighted blossom matching, biconnected
components, cycle bases and a bounded simple-cycle search, all in networkx.
That function is reimplemented in Rust *including* networkx's iteration
orders (dict insertion order, CPython set slot order, subgraph-view rules),
so the same Kekulé structure and the same aromatic cycles come out: the
resulting graph is identical, attribute for attribute.

* ``correct_aromatic_rings`` — drop-in for ``pysmiles.correct_aromatic_rings``.
* ``read_smiles`` — ``pysmiles.read_smiles`` using it (and a valence cache
  in ``fill_valence`` / ``bonds_missing``).
* ``install()`` / ``uninstall()`` — patch pysmiles itself.

Graphs with non-int node keys, custom thresholds, or atoms whose valence
pysmiles can't work out are handled by pysmiles.
"""
import sys
import types

import networkx as nx
from pysmiles import smiles_helper as _sh

from ._core import pysmiles as _rs

__all__ = ["correct_aromatic_rings", "read_smiles", "install", "uninstall"]

_rsm = sys.modules["pysmiles.read_smiles"]
_pkg = sys.modules["pysmiles"]
_upstream = _sh.correct_aromatic_rings
_AROM = tuple(_sh.AROMATIC_ATOMS)
_MISSING = object()
_VALUES = (None, 1, 2, 1.5)
_valence_cache = {}
_LIMIT = 2**61 - 1


def _valence(d):
    key = (d.get("element", "*"), d.get("charge", 0))
    try:
        return _valence_cache[key]
    except (KeyError, TypeError):
        pass
    v = list(_sh.valence(d))  # may raise -> caller falls back
    try:
        _valence_cache[key] = v
    except TypeError:
        pass
    return v


def _fast(mol, strict):
    if type(mol) is not nx.Graph:
        return False
    nodes = list(mol)
    index = {}
    for i, n in enumerate(nodes):
        if type(n) is not int or n < 0 or n >= _LIMIT:
            return False
        index[n] = i
    nd = mol._node
    arom, star, arel, hc, val = [], [], [], [], []
    for n in nodes:
        d = nd[n]
        a = bool(d.get("aromatic"))
        el = d.get("element", "*")
        h = d.get("hcount", 0)
        if type(el) is not str or type(h) not in (int, float):
            return False
        s = el == "*"
        arom.append(a)
        star.append(s)
        arel.append(el in _AROM)
        hc.append(float(h))
        if a and not s:
            try:
                val.append(_valence(d))
            except Exception:
                return False
        else:
            val.append(None)
    adj = mol._adj
    adjl = [[index[w] for w in adj[n]] for n in nodes]
    elist = []
    edges = []
    for u, v, dd in mol.edges(data=True):
        if u == v:
            return False
        o = dd.get("order", _MISSING)
        if o is _MISSING:
            o = None
        elif type(o) in (int, float):
            o = float(o)
        else:
            return False
        elist.append((u, v))
        edges.append((index[u], index[v], o))
    r = _rs.correct_aromatic_rings([n for n in nodes], arom, star, arel, hc, val, adjl, edges)
    if r is None:
        return False
    flags, codes, warn = r
    if warn:
        if strict:
            return False  # pysmiles raises (after the same partial changes)
        _sh.LOGGER.warning("Your molecule is invalid and cannot be kekulized.")
    for n, f in zip(nodes, flags):
        nd[n]["aromatic"] = f
    for (u, v), c in zip(elist, codes):
        if c:
            adj[u][v]["order"] = _VALUES[c]
    nx._clear_cache(mol)
    return True


def correct_aromatic_rings(mol, strict=True, estimation_threshold=None, max_ring_size=None):
    """Drop-in for ``pysmiles.correct_aromatic_rings``."""
    if estimation_threshold is None and max_ring_size is None and _fast(mol, strict):
        return None
    return _upstream(mol, strict=strict, estimation_threshold=estimation_threshold, max_ring_size=max_ring_size)


def _clone(fn, **overrides):
    g = dict(fn.__globals__)
    g.update(overrides)
    f = types.FunctionType(fn.__code__, g, fn.__name__, fn.__defaults__, fn.__closure__)
    f.__kwdefaults__ = fn.__kwdefaults__
    f.__doc__ = fn.__doc__
    return f


def bonds_missing(mol, node_idx, use_order=True):
    """``pysmiles.bonds_missing`` with valences cached per (element, charge)."""
    if use_order is not True or type(mol) is not nx.Graph:
        return _sh.bonds_missing(mol, node_idx, use_order)
    d = mol._node[node_idx]
    bonds = sum([dd.get("order", 1) for dd in mol._adj[node_idx].values()])
    bonds += d.get("hcount", 0)
    val = _valence(d)
    if not val:
        return 0
    val = [v for v in val if v >= bonds] or val[-1:]
    return int(val[0] - bonds)


fill_valence = _clone(_sh.fill_valence, bonds_missing=bonds_missing)
read_smiles = _clone(_rsm.read_smiles, correct_aromatic_rings=correct_aromatic_rings,
                     bonds_missing=bonds_missing, fill_valence=fill_valence)


def install():
    _sh.correct_aromatic_rings = correct_aromatic_rings
    _rsm.correct_aromatic_rings = correct_aromatic_rings
    _pkg.correct_aromatic_rings = correct_aromatic_rings


def uninstall():
    _sh.correct_aromatic_rings = _upstream
    _rsm.correct_aromatic_rings = _upstream
    _pkg.correct_aromatic_rings = _upstream
