"""Faster ``chemlib`` compounds (tested with chemlib 2.2.4).

``chemlib.Compound("C6H12O6")`` takes ~30 ms because every *atom* builds an
``Element`` through a boolean-mask lookup on a pandas DataFrame. Here each
element's property dict is read from chemlib's own table once and reused,
and the formula regexes run in Rust. Objects, attribute values and types are
the same as chemlib's (each ``Element`` still gets its own ``properties``
dict). Unknown symbols and non-ASCII formulas go to chemlib.

* ``Element``, ``Compound`` — subclasses of chemlib's classes.
* ``install()`` / ``uninstall()`` — patch chemlib so ``Reaction``,
  ``Combustion``, ``Solution`` ... all benefit.
* ``batch_molar_mass(formulas)`` — NumPy array of molar masses (new).
"""
import re

import numpy as np
from chemlib import chemistry as _ch
from chemlib import parse as _parse

from ._core import chemlib as _rs

__all__ = ["Element", "Compound", "parse_formula", "install", "uninstall", "batch_molar_mass"]

_upstream_parse_formula = _parse.parse_formula
_upstream_element_init = _ch.Element.__init__
_upstream_compound_init = _ch.Compound.__init__
_props = {}


def _properties(symbol):
    p = _props.get(symbol)
    if p is None:
        p = _ch.pte.get_element_properties_from_symbol(symbol)  # raises like chemlib
        _props[symbol] = p
    return p


def parse_formula(formula):
    """Drop-in for ``chemlib.parse.parse_formula``."""
    r = _rs.parse_formula(formula) if type(formula) is str else None
    if r is None:
        return _upstream_parse_formula(formula)
    return dict(r)


def _element_init(self, symbol):
    if type(symbol) is not str:
        return _upstream_element_init(self, symbol)
    p = _properties(symbol)
    d = self.__dict__
    d["properties"] = dict(p)
    d.update(p)


def _compound_init(self, formula):
    formula = formula.translate(_ch.REV_SUB)
    occ = _rs.parse_formula(formula)
    if not occ:  # None (chemlib decides) or empty (chemlib raises IndexError)
        return _upstream_compound_init(self, formula)
    self.occurences = dict(occ)
    elements = []
    parts = []
    cls = _ch.Element  # the global that chemlib's Compound uses
    for symbol, count in occ:
        parts.append(f"{symbol}{count}")
        for _ in range(count):
            e = cls.__new__(cls)
            _element_init(e, symbol)
            elements.append(e)
    self.elements = elements
    self.formula = "".join(parts).translate(_ch.SUB)
    self.coefficient = 1 if not self.formula[0].isdigit() else int(re.match(r"\d+", self.formula))


class Element(_ch.Element):
    __init__ = _element_init


class Compound(_ch.Compound):
    __init__ = _compound_init


def install():
    _ch.Element.__init__ = _element_init
    _ch.Compound.__init__ = _compound_init
    _parse.parse_formula = parse_formula
    _ch.parse_formula = parse_formula


def uninstall():
    _ch.Element.__init__ = _upstream_element_init
    _ch.Compound.__init__ = _upstream_compound_init
    _parse.parse_formula = _upstream_parse_formula
    _ch.parse_formula = _upstream_parse_formula


_table = None


def batch_molar_mass(formulas):
    """Molar masses (g/mol) as float64, summed the way ``Compound.molar_mass`` does."""
    global _table
    if _table is None:
        syms = [str(s) for s in _ch.pte["Symbol"]]
        _table = (syms, [float(_properties(s)["AtomicMass"]) for s in syms])
    formulas = list(formulas)
    m = np.asarray(_rs.batch_molar_mass([f.translate(_ch.REV_SUB) if type(f) is str else "" for f in formulas],
                                        *_table), dtype=np.float64)
    for i in np.flatnonzero(np.isnan(m)):
        m[i] = _ch.Compound(formulas[i]).molar_mass()
    return m
