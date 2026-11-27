"""Rust-backed ``chemformula`` (tested with chemformula 1.5.1).

``ChemFormula`` subclasses ``chemformula.ChemFormula``. The formula is
cleaned, bracket-resolved and counted once in Rust (upstream re-parses the
string with regular expressions on every property access and rebuilds its
element tables on every lookup); all results, including error messages,
are identical. Arithmetic (``+``, ``-``, ``*``) returns the subclass.
"""
import chemformula as _cfpkg
from chemformula import chemformula as _cf
from chemformula import config as _config
from chemformula import elements as _el
from chemformula.chemformula import ChemFormulaDict, ChemFormulaDictFloat, ChemFormulaString  # noqa: F401

from ._core import chemformula as _rs

__all__ = ["ChemFormula", "ChemFormulaString", "ChemFormulaDict", "ChemFormulaDictFloat"]

_tables = {}


def _weights():
    """atomic_weight() for every valid symbol, cached per AllowHydrogenIsotopes setting."""
    key = bool(_config.AllowHydrogenIsotopes)
    t = _tables.get(key)
    if t is None:
        syms = _el.get_valid_element_symbols()
        t = (frozenset(syms), {s: _el.atomic_weight(s) for s in syms})
        _tables[key] = t
    return t


class ChemFormula(_cf.ChemFormula):
    __doc__ = _cf.ChemFormula.__doc__

    def __init__(self, formula, charge=0, name=None, cas=None):
        ChemFormulaString.__init__(self, formula, charge)
        self.name = name
        self.cas = cas
        r = _rs.parse(self.formula)
        if r is None:
            self._elems = None
            self._clean_formula = self._clean_up_formula()
            self._check_formula(self._clean_formula)
            self._resolved_formula = self._resolve_brackets(self._clean_formula)
        else:
            self._clean_formula, self._resolved_formula, self._elems = r
        _ = self.mass_fraction

    @property
    def element(self):
        if self._elems is None:
            return _cf.ChemFormula.element.fget(self)
        valid = _weights()[0]
        for sym, n in self._elems:  # same checks, same order as ChemFormulaDict.__setitem__
            if sym not in valid:
                raise ValueError(f"Invalid Element Symbol (unknown element symbol '{sym}')")
        d = ChemFormulaDict()
        dict.update(d, self._elems)
        return d

    @property
    def formula_weight(self):
        if self._elems is None:
            return _cf.ChemFormula.formula_weight.fget(self)
        self.element  # validation
        w = _weights()[1]
        total = 0.0
        for sym, n in self._elems:
            total += n * w[sym]
        return float(total)

    @property
    def mass_fraction(self):
        if self._elems is None:
            return _cf.ChemFormula.mass_fraction.fget(self)
        fw = self.formula_weight
        w = _weights()[1]
        d = ChemFormulaDictFloat()
        for sym, n in self._elems:
            dict.__setitem__(d, sym, float((n * w[sym]) / fw))
        return d

    def __add__(self, other):
        return _as_rs(super().__add__(other))

    def __sub__(self, other):
        return _as_rs(super().__sub__(other))

    def __mul__(self, factor):
        return _as_rs(super().__mul__(factor))

    def __rmul__(self, factor):
        return self.__mul__(factor)


def _as_rs(r):
    if isinstance(r, _cf.ChemFormula) and not isinstance(r, ChemFormula):
        return ChemFormula(r.formula, r.charge)
    return r
