"""Rust-backed formula parsing for ``periodictable`` (tested with 2.1.0).

periodictable parses formula strings with a pyparsing grammar, which costs
hundreds of microseconds per call. :func:`parse_formula` and :func:`formula`
run the same grammar in Rust and build the identical ``Formula`` structure
(same atoms, counts, int/float types, nesting and density). Mixture
syntax (``wt%``, ``vol%``, layers, absolute masses), FASTA sequences,
unicode subscripts and every malformed input go to periodictable itself.

``install()`` patches ``periodictable.formulas.parse_formula`` so the whole
package (``formula()``, ``mix_by_weight``, ``neutron_sld``, ...) uses the
fast parser.
"""
import periodictable as _pt
from periodictable import formulas as _f
from periodictable.core import default_table

from ._core import periodictable as _rs

__all__ = ["parse_formula", "formula", "install", "uninstall"]

_upstream_parse_formula = _f.parse_formula
_NOVAL = 2**64 - 1


def _atom(table, sym, iso, ion):
    a = table.symbol(sym)
    if iso != 0:
        a = a[iso]
    if ion != 0:
        a = a.ion[ion]
    return a


def _build(tokens, table, cache):
    out = []
    for t in tokens:
        if t[0] == 0:
            key = (t[2], t[3], t[4])
            out.append((t[1], cache[key]))
        else:
            out.append((t[1], _build(t[2], table, cache)))
    return tuple(out)


def parse_formula(formula_str, table=None):
    """Drop-in for ``periodictable.formulas.parse_formula``."""
    table = default_table(table)
    r = _rs.parse(formula_str) if isinstance(formula_str, str) else None
    if r is None:
        return _upstream_parse_formula(formula_str, table=table)
    tokens, density, lookups = r
    cache = {}
    try:
        for sym, iso, ion in lookups:  # periodictable looks every one of these up while parsing
            if iso == _NOVAL:
                table.symbol(sym)
            elif (sym, iso, ion) not in cache:
                cache[(sym, iso, ion)] = _atom(table, sym, iso, ion)
    except Exception:
        return _upstream_parse_formula(formula_str, table=table)
    chem = _f.Formula(structure=_build(tokens, table, cache))
    if density is not None:
        value, form = density
        if form == "n":
            chem.natural_density = value
        else:
            chem.density = value
    return chem


def formula(compound=None, density=None, natural_density=None, name=None, table=None):
    """Drop-in for ``periodictable.formula`` using the Rust parser for strings."""
    if isinstance(compound, str) and compound != "":
        try:
            chem = parse_formula(compound, table=table)
        except ValueError as exception:
            raise ValueError(str(exception))
        if name:
            chem.name = name
        if density is not None:
            chem.density = density
        elif natural_density is not None:
            chem.natural_density = natural_density
        return chem
    return _f.formula(compound, density=density, natural_density=natural_density, name=name, table=table)


def install():
    """Make periodictable itself use the Rust parser."""
    _f.parse_formula = parse_formula


def uninstall():
    _f.parse_formula = _upstream_parse_formula
