"""Rust-backed ``molmass`` (tested against molmass 2026.11.1).

``Formula`` is a subclass of ``molmass.Formula`` whose parsing, masses,
Hill notation, composition and isotope spectrum run in Rust and give
bit-identical results. Inputs molmass routes through its preprocessors
(mass fractions, peptide/oligo sequences) and every invalid formula are
handed to molmass itself, so errors and messages are unchanged.

Enhancement: :func:`batch_mass` computes many masses in parallel.
"""
from functools import cached_property

import numpy as np

import molmass as _mm
from molmass import *  # noqa: F401,F403  (re-export the full molmass API)
from molmass.molmass import (Composition, Isotope, Spectrum, FormulaError,  # noqa: F401
                             GROUPS)

from ._core import molmass as _rs

__all__ = [n for n in dir(_mm) if not n.startswith("_")] + ["batch_mass"]


class Formula(_mm.Formula):
    __doc__ = _mm.Formula.__doc__

    def __init__(self, formula='', /, groups=None, *, parse_groups=True, parse_oligos=True,
                 parse_fractions=True, parse_arithmetic=True, allow_empty=True):
        r = None
        if isinstance(formula, str):
            g = None if groups is None else list(groups.items())
            r = _rs.parse(formula, g, parse_groups, parse_oligos, parse_fractions, parse_arithmetic, allow_empty)
        if r is None:
            self._rs = None
            super().__init__(formula, groups, parse_groups=parse_groups, parse_oligos=parse_oligos,
                             parse_fractions=parse_fractions, parse_arithmetic=parse_arithmetic,
                             allow_empty=allow_empty)
            return
        self._rs = r if r.ok else None
        self._formula = r.expanded
        self._formula_nocharge = r.nocharge
        self._charge = r.charge

    @cached_property
    def _elements(self):
        if self._rs is None:
            return _mm.Formula._elements.func(self)
        return {sym: dict(isos) for sym, isos in self._rs.elements()}

    @cached_property
    def formula(self):
        return self._rs.hill(1) if self._rs is not None else _mm.Formula.formula.func(self)

    @cached_property
    def empirical(self):
        return self._rs.hill(self.gcd) if self._rs is not None else _mm.Formula.empirical.func(self)

    @cached_property
    def atoms(self):
        return self._rs.atoms() if self._rs is not None else _mm.Formula.atoms.func(self)

    @cached_property
    def gcd(self):
        return self._rs.gcd() if self._rs is not None else _mm.Formula.gcd.func(self)

    @cached_property
    def mass(self):
        return self._rs.mass() if self._rs is not None else _mm.Formula.mass.func(self)

    @property
    def isotope(self):
        if self._rs is None:
            return _mm.Formula.isotope.fget(self)
        m, a, n = self._rs.isotope()
        return Isotope(m, a, n, self._charge)

    def composition(self, *, isotopic=True):
        if self._rs is None:
            return super().composition(isotopic=isotopic)
        return Composition(self._rs.composition(isotopic))

    def spectrum(self, *, min_fraction=1e-16, min_intensity=None):
        if self._rs is None or not 0.0 <= min_fraction <= 1.0:
            return super().spectrum(min_fraction=min_fraction, min_intensity=min_intensity)
        rows = self._rs.spectrum(float(min_fraction), None if min_intensity is None else float(min_intensity))
        return Spectrum({k: [m, f] for k, m, f in rows}, self._charge)

    # arithmetic returns our subclass
    def __mul__(self, number, /):
        r = super().__mul__(number)
        return r if r is NotImplemented else Formula(r.expanded)

    def __add__(self, other, /):
        r = super().__add__(other)
        return r if r is NotImplemented else Formula(r.expanded)

    def __sub__(self, other, /):
        r = super().__sub__(other)
        return r if r is NotImplemented else Formula(r.expanded)


def batch_mass(formulas, monoisotopic=False):
    """Average (or monoisotopic) masses of many formulas as a float64 array.

    Runs in parallel. Formulas molmass would reject raise FormulaError, as
    ``Formula(f).mass`` would."""
    items = list(formulas)
    out = _rs.batch_mass(items, bool(monoisotopic))
    for i in np.flatnonzero(np.isnan(out)):
        f = Formula(items[i])
        out[i] = f.monoisotopic_mass if monoisotopic else f.mass
    return out
