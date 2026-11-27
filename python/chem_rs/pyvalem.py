"""Rust-backed ``pyvalem.formula.Formula`` parsing (tested with PyValem 3.1.0).

PyValem parses every formula with a pyparsing grammar (about 200 µs each),
and ``StatefulSpecies`` and ``Reaction`` parse formulas all the time. This
module runs the same grammar and attribute builder in Rust and fills in the
identical attributes: ``formula``, ``html``, ``latex``, ``slug``, ``charge``,
``natoms``, ``rmm``/``mass``, ``atoms`` (the same ``Atom`` objects) and
``atom_stoich`` (same key order). Special cases (``e``, ``hv``, ``M`` ...)
and every invalid formula go to PyValem, so exceptions are unchanged.

* ``Formula`` — subclass of ``pyvalem.formula.Formula`` using the fast path.
* ``install()`` / ``uninstall()`` — patch ``pyvalem.formula.Formula`` itself,
  so all of PyValem (states, reactions) gets the speed-up.
* ``parse_batch`` / ``batch_mass`` — multi-threaded helpers (new).
"""
from collections import defaultdict

import numpy as np
from pyvalem import formula as _pf
from pyvalem.atom_data import atoms as _atoms, isotopes as _isotopes

from ._core import pyvalem as _rs

__all__ = ["Formula", "install", "uninstall", "parse_batch", "batch_mass"]

_rs.set_tables({k: v.mass for k, v in _atoms.items()},
               {k: v.mass for k, v in _isotopes.items()})

_upstream_parse = _pf.Formula._parse_formula


def _apply(self, r):
    (self.formula, self.html, self.latex, self.slug, self.charge,
     self.natoms, self.rmm, stoich) = r
    self.mass = self.rmm
    st = self.atom_stoich
    for key, n, iso in stoich:
        self.atoms.add(_isotopes[key] if iso else _atoms[key])
        st[key] = n


def _fast_parse(self, formula):
    r = _rs.parse(formula) if type(formula) is str else None
    if r is None:
        return _upstream_parse(self, formula)
    _apply(self, r)


class Formula(_pf.Formula):
    """``pyvalem.formula.Formula`` with the Rust parser."""
    _parse_formula = _fast_parse


def install():
    """Make ``pyvalem.formula.Formula`` (and everything built on it) use Rust."""
    _pf.Formula._parse_formula = _fast_parse


def uninstall():
    _pf.Formula._parse_formula = _upstream_parse


def parse_batch(formulas, cls=_pf.Formula):
    """Parse many formulas in parallel; invalid ones raise as in PyValem."""
    formulas = list(formulas)
    out = []
    for s, r in zip(formulas, _rs.parse_batch([f if type(f) is str else "" for f in formulas])):
        if r is None or type(s) is not str:
            out.append(cls(s))
            continue
        f = cls.__new__(cls)
        f.formula = s
        f.atoms = set()
        f.atom_stoich = defaultdict(int)
        f.charge = 0
        f.natoms = 0
        f.rmm = 0.0
        f.html = f.latex = f.slug = ""
        f.mass = 0.0
        _apply(f, r)
        out.append(f)
    return out


def batch_mass(formulas):
    """Masses as a float64 array (NaN for an undefined mass, e.g. ``CFx`` or
    ``Tc``); strings the fast path can't take are computed by PyValem."""
    formulas = list(formulas)
    m, ok = _rs.batch_mass([f if type(f) is str else "" for f in formulas])
    m = np.asarray(m, dtype=np.float64)
    for i in np.flatnonzero(~np.asarray(ok, dtype=bool)):
        v = _pf.Formula(formulas[i]).rmm
        m[i] = np.nan if v is None else v
    return m
