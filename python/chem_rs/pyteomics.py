"""Fast paths for ``pyteomics`` (tested with Pyteomics 5.0).

Plain peptide sequences (one-letter, uppercase ASCII, no modifications or
explicit termini) take an exact fast path. Anything else, and any error,
goes to Pyteomics unchanged, so results, types, warnings and exceptions are
the same. Values are bit-identical: dict iteration order, CPython's
compensated ``sum()`` and every ``+=`` are reproduced.

Drop-ins (enabled by ``install()``):

* ``Composition`` built from a sequence, and ``Composition.mass`` (so also
  ``calculate_mass``, ``most_probable_isotopic_composition`` and friends)
* ``fast_mass2``, ``fragment_series``
* ``electrochem.charge``, ``electrochem.pI``
* ``achrom.calculate_RT``

New batch functions (Rust, multi-core, return NumPy arrays):

* ``calculate_mass_batch(seqs, ...)``
* ``fast_mass_batch(seqs, ...)``, ``fast_mass2_batch(seqs, ...)``
* ``pI_batch(seqs, ...)``, ``charge_batch(seqs, pH, ...)``
* ``calculate_RT_batch(seqs, RC_dict)``
* ``fragment_series_batch(peptides, ...)``
"""
import types
from collections import Counter
from collections.abc import Iterable

import numpy as np
from pyteomics import achrom as _ach
from pyteomics import electrochem as _ec
from pyteomics import mass as _mass_pkg
from pyteomics import proforma as _pf
from pyteomics.auxiliary import PyteomicsError
from pyteomics.mass import mass as _mm

from ._core import pyteomics as _rs

__all__ = ["calculate_mass", "Composition", "fast_mass2", "fragment_series", "charge", "pI", "calculate_RT",
           "calculate_mass_batch", "fast_mass_batch", "fast_mass2_batch", "pI_batch", "charge_batch",
           "calculate_RT_batch", "fragment_series_batch", "install", "uninstall"]

NTERM, CTERM, NLAB = 128, 129, 130
_up = {
    "_from_sequence": _mm.Composition._from_sequence,
    "mass": _mm.Composition.mass,
    "fast_mass2": _mm.fast_mass2,
    "fragment_series": _mm.fragment_series,
    "charge": _ec.charge,
    "pI": _ec.pI,
    "calculate_RT": _ach.calculate_RT,
}


def _plain(s):
    return type(s) is str and s.isascii() and s.isalpha() and s.isupper()


# --------------------------------------------------------------------------- Composition

_iso_memo = {}


def _parse_iso(key):
    try:
        return _iso_memo[key]
    except KeyError:
        r = _iso_memo[key] = _mm._parse_isotope_string(key)
        return r


def _norm(key):
    el, num = _parse_iso(key)
    return _mm._make_isotope_string(el, num)


def _seq_comp(seq, aa_comp):
    """Upstream ``_from_parsed_sequence`` accumulation for a plain sequence,
    or None to fall back. Same totals and same key order (first touch)."""
    if not _plain(seq):
        return None
    comp = {}
    try:
        for label, n in [("H-", 1), *Counter(seq).items(), ("-OH", 1)]:
            for elem, cnt in aa_comp[label].items():
                if type(cnt) is not int:
                    return None
                comp[elem] = comp.get(elem, 0) + cnt * n
    except (KeyError, AttributeError, TypeError):
        return None
    return comp


def _from_sequence(self, sequence, aa_comp):
    comp = _seq_comp(sequence, aa_comp)
    if comp is None:
        return _up["_from_sequence"](self, sequence, aa_comp)
    self.clear()
    for key, num in comp.items():
        self[_norm(key)] = num


def _comp_mass(self, **kwargs):
    # Composition.mass with memoised isotope-label parsing.
    mass_data = kwargs.get('mass_data', _mm.nist_mass)
    mass = 0.0
    average = kwargs.get('average', False)
    try:
        for isotope_string, amount in self.items():
            element_name, isotope_num = _parse_iso(isotope_string)
            if (not isotope_num) and average:
                for isotope, data in mass_data[element_name].items():
                    if isotope:
                        mass += (amount * data[0] * data[1])
            else:
                mass += (amount * mass_data[element_name][isotope_num][0])
    except KeyError as e:
        raise PyteomicsError('No mass information for element: {}'.format(e.args[0]))
    return self._mass_to_mz(mass, self, **kwargs)


class Composition(_mm.Composition):
    """``pyteomics.mass.Composition`` with the fast sequence path."""
    _from_sequence = _from_sequence
    mass = _comp_mass


calculate_mass = types.FunctionType(_mm.calculate_mass.__code__, {**_mm.__dict__, "Composition": Composition},
                                    "calculate_mass", _mm.calculate_mass.__defaults__)
calculate_mass.__doc__ = "Drop-in ``pyteomics.mass.calculate_mass`` using the fast ``Composition``."


def _patch_comp(on):
    _mm.Composition._from_sequence = _from_sequence if on else _up["_from_sequence"]
    _mm.Composition.mass = _comp_mass if on else _up["mass"]


# --------------------------------------------------------------------------- batch mass

def _carrier(charge, mass_data, average, kwargs):
    """The charge-carrier block of ``Composition._mass_to_mz``: (mass, num)."""
    charge_carrier = kwargs.get('charge_carrier')
    ccharge = kwargs.get('carrier_charge')
    C = _mm.Composition
    if isinstance(charge_carrier, dict):
        carrier_comp = C(charge_carrier)
        if ccharge and _mm.PROTON in carrier_comp:
            raise PyteomicsError('`carrier_charge` specified but the charge carrier contains protons.')
        carrier_charge = ccharge or carrier_comp[_mm.PROTON]
        if not carrier_charge:
            raise PyteomicsError('Charge carrier charge not specified.')
    else:
        carrier_comp, carrier_charge = C._parse_carrier(charge_carrier)
        if carrier_charge and ccharge:
            raise PyteomicsError('Both `carrier_charge` and charge in carrier spec are given.')
        carrier_charge = ccharge or carrier_charge
        if not carrier_charge:
            raise PyteomicsError('Charge of the charge carrier group not specified.')
    if charge % carrier_charge:
        raise PyteomicsError('The `charge` must be a multiple of the carrier charge. Given: {} and {}'.format(
            charge, carrier_charge))
    num = charge // carrier_charge
    return carrier_comp.mass(mass_data=mass_data, average=average, charge=0), num


def _mass_tables(aa_comp, ion, mass_data, average):
    """Label and mass tables for the Rust kernel, or None if any input is outside
    what it reproduces exactly."""
    keys, kid = [], {}

    def key_id(k):
        if type(k) is not str or _norm(k) != k or k == _mm.PROTON:
            raise ValueError
        if k not in kid:
            kid[k] = len(keys)
            keys.append(k)
        return kid[k]

    try:
        labels = [None] * NLAB
        for code in range(65, 91):
            c = chr(code)
            if c in aa_comp:
                labels[code] = [(key_id(e), n) for e, n in aa_comp[c].items()]
        labels[NTERM] = [(key_id(e), n) for e, n in aa_comp["H-"].items()]
        labels[CTERM] = [(key_id(e), n) for e, n in aa_comp["-OH"].items()]
        ion_items = [(key_id(e), n) for e, n in ion.items()]
        for lab in labels:
            if lab is not None and any(type(n) is not int for _, n in lab):
                return None
        if any(type(n) is not int for _, n in ion_items):
            return None
    except (ValueError, KeyError, AttributeError, TypeError):
        return None
    terms = []
    for k in keys:
        el, iso = _parse_iso(k)
        try:
            if not iso and average:
                terms.append([(float(d[0]), float(d[1])) for i, d in mass_data[el].items() if i])
            else:
                terms.append([(float(mass_data[el][iso][0]), None)])
        except (KeyError, TypeError, IndexError):
            terms.append(None)
    return labels, ion_items, terms


def calculate_mass_batch(sequences, aa_comp=None, mass_data=None, average=False, ion_type=None, charge=None,
                         ion_comp=None, **kwargs):
    """``[calculate_mass(sequence=s, ...) for s in sequences]`` as a float64 array.

    Accepts the keyword arguments of ``calculate_mass`` that apply to a
    sequence (``charge_carrier``, ``carrier_charge``, ``absolute`` too)."""
    seqs = list(sequences)
    aa_comp = _mm.std_aa_comp if aa_comp is None else aa_comp
    mass_data = _mm.nist_mass if mass_data is None else mass_data
    ion_comp = _mm.std_ion_comp if ion_comp is None else ion_comp
    kw = dict(kwargs, aa_comp=aa_comp, mass_data=mass_data, average=average, ion_comp=ion_comp)
    if ion_type is not None:
        kw["ion_type"] = ion_type
    if charge is not None:
        kw["charge"] = charge
    one = lambda s: _mm.calculate_mass(sequence=s, **kw)  # noqa: E731
    ok = type(charge) is int or charge is None
    tabs = None
    if ok and all(type(s) is str for s in seqs):
        ion = {}
        if ion_type is not None:
            ion = ion_comp[ion_type]
            _mm._warn_about_ion_type(ion_type, ion_comp)
        tabs = _mass_tables(aa_comp, ion, mass_data, average)
    if tabs is None:
        return np.array([one(s) for s in seqs], dtype=float)
    cm, num = (0.0, 0)
    if charge:
        cm, num = _carrier(charge, mass_data, average, kw)
        if type(num) is not int:
            return np.array([one(s) for s in seqs], dtype=float)
    labels, ion_items, terms = tabs
    out, bad = _rs.calculate_mass_batch(seqs, labels, ion_items, terms, charge or 0, float(cm), num,
                                        bool(kw.get("absolute", True)))
    for i in bad:
        out[i] = one(seqs[i])
    return out


def _aa_table(aa_mass):
    t = [None] * 128
    for code in range(65, 91):
        v = aa_mass.get(chr(code))
        if type(v) is float:
            t[code] = v
    return t


_aa_cache = {}


def _aa_obj(aa_mass):
    try:
        snap = tuple(aa_mass.items())
        hit = _aa_cache.get(snap)
    except (TypeError, AttributeError):
        return None
    if hit is None:
        if len(_aa_cache) > 64:
            _aa_cache.clear()
        hit = _aa_cache[snap] = _rs.AaTable(_aa_table(aa_mass))
    return hit


def _ion_add(ion_type, kwargs, mass_data):
    if not ion_type:
        return None
    ion_comp = kwargs.get('ion_comp', _mm.std_ion_comp)
    try:
        icomp = ion_comp[ion_type]
    except KeyError:
        raise PyteomicsError('Unknown ion type: {}'.format(ion_type))
    _mm._warn_about_ion_type(ion_type, ion_comp)
    return sum(mass_data[element][0][0] * num for element, num in icomp.items())


def _finish_args(charge, kwargs, mass_data):
    proton = mass_data['H+'][0][0] if charge else 0.0
    return charge or 0, float(proton), bool(kwargs.get('absolute', True))


def fast_mass_batch(sequences, ion_type=None, charge=None, **kwargs):
    """``[fast_mass(s, ion_type, charge, **kwargs) for s in sequences]`` as an array."""
    seqs = list(sequences)
    one = lambda s: _mm.fast_mass(s, ion_type, charge, **kwargs)  # noqa: E731
    aa_mass = kwargs.get('aa_mass', _mm.std_aa_mass)
    mass_data = kwargs.get('mass_data', _mm.nist_mass)
    if not (type(charge) is int or charge is None) or not all(type(s) is str for s in seqs):
        return np.array([one(s) for s in seqs], dtype=float)
    base = mass_data['H'][0][0] * 2 + mass_data['O'][0][0]
    ion = _ion_add(ion_type, kwargs, mass_data)
    if type(base) is not float or (ion is not None and type(ion) is not float):
        return np.array([one(s) for s in seqs], dtype=float)
    out, bad = _rs.fast_mass_batch(seqs, _aa_table(aa_mass), base, ion, *_finish_args(charge, kwargs, mass_data))
    for i in bad:
        out[i] = one(seqs[i])
    return out


def _term_masses(aa_mass, mass_data):
    # calculate_mass(formula='H') == 0.0 + 1*H ; formula 'OH' == (0.0 + 1*O) + 1*H
    try:
        h, o = mass_data['H'][0][0], mass_data['O'][0][0]
    except (KeyError, TypeError, IndexError):
        h = o = None
    if type(h) is float and type(o) is float:
        return [aa_mass['H-'] if 'H-' in aa_mass else 0.0 + 1 * h,
                aa_mass['-OH'] if '-OH' in aa_mass else (0.0 + 1 * o) + 1 * h]
    vals = []
    for label, group in (("H-", "H"), ("-OH", "OH")):
        if label in aa_mass:
            vals.append(aa_mass[label])
        else:
            vals.append(_mm.calculate_mass(formula=group, mass_data=mass_data))
    return vals


def fast_mass2_batch(sequences, ion_type=None, charge=None, **kwargs):
    """``[fast_mass2(s, ion_type, charge, **kwargs) for s in sequences]`` as an array."""
    seqs = list(sequences)
    one = lambda s: _up["fast_mass2"](s, ion_type, charge, **kwargs)  # noqa: E731
    aa_mass = kwargs.get('aa_mass', _mm.std_aa_mass)
    mass_data = kwargs.get('mass_data', _mm.nist_mass)
    if not (type(charge) is int or charge is None) or not all(type(s) is str for s in seqs):
        return np.array([one(s) for s in seqs], dtype=float)
    try:
        nt, ct = _term_masses(aa_mass, mass_data)
    except PyteomicsError:
        return np.array([one(s) for s in seqs], dtype=float)
    ion = _ion_add(ion_type, kwargs, mass_data)
    if any(type(x) is not float for x in (nt, ct)) or (ion is not None and type(ion) is not float):
        return np.array([one(s) for s in seqs], dtype=float)
    out, bad = _rs.fast_mass2_batch(seqs, _aa_table(aa_mass), nt, ct, ion, *_finish_args(charge, kwargs, mass_data))
    for i in bad:
        out[i] = one(seqs[i])
    return out


def fast_mass2(sequence, ion_type=None, charge=None, **kwargs):
    """Drop-in ``pyteomics.mass.fast_mass2``."""
    if not _plain(sequence) or not (type(charge) is int or charge is None):
        return _up["fast_mass2"](sequence, ion_type, charge, **kwargs)
    aa_mass = kwargs.get('aa_mass', _mm.std_aa_mass)
    mass_data = kwargs.get('mass_data', _mm.nist_mass)
    tab = _aa_obj(aa_mass)
    try:
        nt, ct = _term_masses(aa_mass, mass_data)
    except PyteomicsError:
        tab = None
    if tab is None or type(nt) is not float or type(ct) is not float:
        return _up["fast_mass2"](sequence, ion_type, charge, **kwargs)
    ion_comp = kwargs.get('ion_comp', _mm.std_ion_comp)
    if (ion_type and ion_type not in ion_comp) or any(type(aa_mass.get(c)) is not float for c in set(sequence)):
        return _up["fast_mass2"](sequence, ion_type, charge, **kwargs)
    ion = _ion_add(ion_type, kwargs, mass_data)
    if ion is not None and type(ion) is not float:
        return _up["fast_mass2"](sequence, ion_type, charge, **kwargs)
    r = tab.fast_mass2(sequence, nt, ct, ion, *_finish_args(charge, kwargs, mass_data))
    if r is None:
        return _up["fast_mass2"](sequence, ion_type, charge, **kwargs)
    return r


# --------------------------------------------------------------------------- fragments

def _pf_ok(seq):
    return _plain(seq) and all(c in _pf.std_aa_mass for c in set(seq))


def fragment_series_batch(peptides, ion_types=('b', 'y'), maxcharge=1, aa_mass=None, mass_data=None, ion_comp=None):
    """``[fragment_series(p, ...) for p in peptides]``."""
    peps = list(peptides)
    one = lambda p: _up["fragment_series"](p, ion_types, maxcharge, aa_mass, mass_data, ion_comp)  # noqa: E731
    if not all(type(i) is str and i in _pf.std_ion_comp for i in ion_types) or type(maxcharge) is not int:
        return [one(p) for p in peps]
    fast = [i for i, p in enumerate(peps) if _pf_ok(p)]
    fseqs = [peps[i] for i in fast]
    aa = [None] * 128
    for c, v in _pf.std_aa_mass.items():
        if len(c) == 1 and c.isascii() and type(v) is float:
            aa[ord(c)] = v
    aa[ord('X')] = 0.0  # skipped by the kernel
    cc = _mm._nist_mass[_mm.PROTON][0][0]
    outs = [None] * len(peps)
    for j in range(len(peps)):
        outs[j] = {}
    ladders = {}
    for ion in ion_types:
        if ion in ladders:
            continue
        reverse = ion[0] in 'xyz'
        mass = 0
        mass += _pf.std_ion_comp[ion].mass(absolute=False)
        mass += _pf._WATER_MASS
        ladders[ion] = _rs.fragments_batch(fseqs, aa, float(mass), reverse)
    fast_pos = {i: k for k, i in enumerate(fast)}
    for j, p in enumerate(peps):
        if j not in fast_pos or any(ladders[ion][fast_pos[j]] is None for ion in ladders):
            outs[j] = one(p)
            continue
        out = outs[j]
        for ion in ion_types:
            masses = ladders[ion][fast_pos[j]]
            for charge in range(1, maxcharge + 1):
                mz = (masses + (charge * cc)) / abs(charge)
                names = [_mm._ion_name(ion, i + 1, charge) for i in range(len(mz))]
                out.setdefault(ion, {}).update(dict(zip(names, mz)))
    return outs


_names = {}


def _ion_names(ion, n, charge):
    key = (ion, n, charge)
    r = _names.get(key)
    if r is None:
        if len(_names) > 4096:
            _names.clear()
        r = _names[key] = [_mm._ion_name(ion, i + 1, charge) for i in range(n)]
    return r


def _pf_table():
    snap = tuple(_pf.std_aa_mass.items())
    hit = _aa_cache.get(("pf", snap))
    if hit is None:
        aa = [None] * 128
        for c, v in _pf.std_aa_mass.items():
            if len(c) == 1 and c.isascii() and type(v) is float:
                aa[ord(c)] = v
        aa[ord('X')] = 0.0
        hit = _aa_cache[("pf", snap)] = _rs.AaTable(aa)
    return hit


def fragment_series(peptide, ion_types=('b', 'y'), maxcharge=1, aa_mass=None, mass_data=None, ion_comp=None):
    """Drop-in ``pyteomics.mass.fragment_series``."""
    if not (_pf_ok(peptide) and type(maxcharge) is int
            and all(type(i) is str and i in _pf.std_ion_comp for i in ion_types)):
        return _up["fragment_series"](peptide, ion_types, maxcharge, aa_mass, mass_data, ion_comp)
    tab = _pf_table()
    cc = _mm._nist_mass[_mm.PROTON][0][0]
    charges = list(range(1, maxcharge + 1))
    out = {}
    for ion in ion_types:
        mass = 0
        mass += _pf.std_ion_comp[ion].mass(absolute=False)
        mass += _pf._WATER_MASS
        lad = tab.fragments(peptide, float(mass), ion[0] in 'xyz', charges, cc)
        if lad is None:
            return _up["fragment_series"](peptide, ion_types, maxcharge, aa_mass, mass_data, ion_comp)
        for charge, mz in zip(charges, lad):
            out.setdefault(ion, {}).update(dict(zip(_ion_names(ion, len(mz), charge), mz)))
    return out


# --------------------------------------------------------------------------- charge / pI

_pk_cache = {}


def _groups(v):
    out = []
    for g in v:
        pk, q = g[0], g[1]
        if type(pk) is not float or type(q) not in (int, float):
            raise TypeError
        out.append((pk, float(q)))
    return out


def _pk_tables(pK, pK_nterm, pK_cterm):
    snap = (tuple((k, tuple(tuple(g) for g in v)) for k, v in pK.items()),
            tuple((k, tuple((a, tuple(tuple(g) for g in b)) for a, b in v.items())) for k, v in pK_nterm.items()),
            tuple((k, tuple((a, tuple(tuple(g) for g in b)) for a, b in v.items())) for k, v in pK_cterm.items()))
    hit = _pk_cache.get(snap)
    if hit is not None:
        return hit
    try:
        pk = [[] for _ in range(NLAB)]
        for code in range(65, 91):
            pk[code] = _groups(pK.get(chr(code), []))
        pk[NTERM] = _groups(pK.get('H-', []))
        pk[CTERM] = _groups(pK.get('-OH', []))
        by = []
        for term, tab in (('H-', pK_nterm), ('-OH', pK_cterm)):
            t = [None] * 128
            if term in tab:
                for code in range(65, 91):
                    if chr(code) in tab[term]:
                        t[code] = _groups(tab[term][chr(code)])
            by.append(t)
        res = (pk, by[0], by[1], _rs.PkTables(pk, by[0], by[1]))
    except (TypeError, IndexError, AttributeError, KeyError):
        res = False
    if len(_pk_cache) > 64:
        _pk_cache.clear()
    _pk_cache[snap] = res
    return res


def _snap_ok(*ds):
    return all(isinstance(d, dict) for d in ds)


def pI_batch(sequences, pI_range=(0.0, 14.0), precision_pI=0.01, **kwargs):
    """``[pI(s, pI_range, precision_pI, **kwargs) for s in sequences]`` as an array."""
    seqs = list(sequences)
    one = lambda s: _up["pI"](s, pI_range, precision_pI, **kwargs)  # noqa: E731
    pK = kwargs.get('pK', _ec.pK_lehninger)
    pK_nterm, pK_cterm = kwargs.get('pK_nterm', {}), kwargs.get('pK_cterm', {})
    lo, hi = pI_range
    tabs = None
    if (_snap_ok(pK, pK_nterm, pK_cterm) and type(lo) is float and type(hi) is float
            and type(precision_pI) in (int, float) and all(type(s) is str for s in seqs)):
        try:
            tabs = _pk_tables(pK, pK_nterm, pK_cterm)
        except TypeError:
            tabs = None
    if not tabs:
        return np.array([one(s) for s in seqs], dtype=float)
    out, bad = _rs.pi_batch(seqs, *tabs[:3], lo, hi, float(precision_pI))
    for i in bad:
        out[i] = one(seqs[i])
    return out


def pI(sequence, pI_range=(0.0, 14.0), precision_pI=0.01, **kwargs):
    """Drop-in ``pyteomics.electrochem.pI``."""
    lo, hi = pI_range
    if not (_plain(sequence) and type(lo) is float and type(hi) is float):
        return _up["pI"](sequence, pI_range, precision_pI, **kwargs)
    pK = kwargs.get('pK', _ec.pK_lehninger)
    pK_nterm, pK_cterm = kwargs.get('pK_nterm', {}), kwargs.get('pK_cterm', {})
    tabs = None
    if _snap_ok(pK, pK_nterm, pK_cterm) and type(precision_pI) in (int, float):
        try:
            tabs = _pk_tables(pK, pK_nterm, pK_cterm)
        except TypeError:
            tabs = None
    r = tabs[3].pi(sequence, lo, hi, float(precision_pI)) if tabs else None
    if r is None:
        return _up["pI"](sequence, pI_range, precision_pI, **kwargs)
    return r


def charge_batch(sequences, pH, **kwargs):
    """Charges of many sequences: an (n_sequences, n_pH) array, or (n,) for a scalar pH."""
    seqs = list(sequences)
    scalar = not isinstance(pH, Iterable)
    phs = [pH] if scalar else list(pH)
    one = lambda s: _up["charge"](s, pH if scalar else phs, **kwargs)  # noqa: E731
    pK = kwargs.get('pK', _ec.pK_lehninger)
    pK_nterm, pK_cterm = kwargs.get('pK_nterm', {}), kwargs.get('pK_cterm', {})
    tabs = None
    if _snap_ok(pK, pK_nterm, pK_cterm) and all(type(p) is float for p in phs) and all(type(s) is str for s in seqs):
        try:
            tabs = _pk_tables(pK, pK_nterm, pK_cterm)
        except TypeError:
            tabs = None
    if not tabs:
        res = np.array([one(s) for s in seqs], dtype=float)
        return res.reshape(len(seqs)) if scalar else res.reshape(len(seqs), len(phs))
    out, bad, _empty = _rs.charge_batch(seqs, *tabs[:3], phs)
    for i in bad:
        out[i] = one(seqs[i])
    return out[:, 0] if scalar else out


def charge(sequence, pH, **kwargs):
    """Drop-in ``pyteomics.electrochem.charge``."""
    tp = type(pH)
    if tp is float:
        phs, scalar = [pH], True
    elif (tp is list or tp is tuple) and all(type(p) is float for p in pH):
        phs, scalar = list(pH), False
    else:
        return _up["charge"](sequence, pH, **kwargs)
    pK = kwargs.get('pK', _ec.pK_lehninger)
    pK_nterm, pK_cterm = kwargs.get('pK_nterm', {}), kwargs.get('pK_cterm', {})
    if not (_plain(sequence) and _snap_ok(pK, pK_nterm, pK_cterm)):
        return _up["charge"](sequence, pH, **kwargs)
    try:
        tabs = _pk_tables(pK, pK_nterm, pK_cterm)
    except TypeError:
        tabs = None
    r = tabs[3].charge(sequence, phs) if tabs else None
    if r is None:
        return _up["charge"](sequence, pH, **kwargs)
    vals = r[0] if r[1] else [0 for _ in phs]
    return vals[0] if scalar else vals


# --------------------------------------------------------------------------- retention time

_rc_cache = {}


def _rc_table(aa):
    snap = tuple(aa.items())
    try:
        hit = _rc_cache.get(snap)
    except TypeError:
        return None
    if hit is not None:
        return hit
    if any(type(k) is str and (k[:5] == 'nterm' or k[:5] == 'cterm') for k in aa):
        res = False
    else:
        t = [None] * 128
        for code in range(65, 91):
            v = aa.get(chr(code))
            if type(v) is float:
                t[code] = v
        res = (t, _rs.AaTable(t))
    if len(_rc_cache) > 64:
        _rc_cache.clear()
    _rc_cache[snap] = res
    return res


def calculate_RT_batch(peptides, RC_dict, raise_no_mod=True):
    """``[calculate_RT(p, RC_dict, raise_no_mod) for p in peptides]`` as an array."""
    peps = list(peptides)
    one = lambda p: _up["calculate_RT"](p, RC_dict, raise_no_mod)  # noqa: E731
    tab = _rc_table(RC_dict['aa']) if all(type(p) is str for p in peps) else None
    if not tab:
        return np.array([one(p) for p in peps], dtype=float)
    sums, bad = _rs.rt_batch(peps, tab[0])
    bad = set(bad)
    lcp, const = RC_dict.get('lcp', 0), RC_dict.get('const', 0)
    lc = {}
    out = np.empty(len(peps))
    for i, p in enumerate(peps):
        if i in bad:
            out[i] = one(p)
            continue
        n = len(p)
        if n not in lc:
            lc[n] = (1.0 + lcp * np.log(n))
        RT = float(sums[i])
        RT *= lc[n]
        RT += const
        out[i] = RT.item()
    return out


def calculate_RT(peptide, RC_dict, raise_no_mod=True):
    """Drop-in ``pyteomics.achrom.calculate_RT``."""
    if not _plain(peptide):
        return _up["calculate_RT"](peptide, RC_dict, raise_no_mod)
    tab = _rc_table(RC_dict['aa'])
    if not tab:
        return _up["calculate_RT"](peptide, RC_dict, raise_no_mod)
    RT = tab[1].rt(peptide)
    if RT is None:
        return _up["calculate_RT"](peptide, RC_dict, raise_no_mod)
    RT *= (1.0 + RC_dict.get('lcp', 0) * np.log(len(peptide)))
    RT += RC_dict.get('const', 0)
    return RT.item()


# --------------------------------------------------------------------------- install

_targets = [
    (_mm, "fast_mass2", fast_mass2), (_mass_pkg, "fast_mass2", fast_mass2),
    (_mm, "fragment_series", fragment_series), (_mass_pkg, "fragment_series", fragment_series),
    (_ec, "charge", charge), (_ec, "pI", pI),
    (_ach, "calculate_RT", calculate_RT),
]


def install():
    """Route Pyteomics' own functions through the fast paths."""
    _patch_comp(True)
    for mod, name, fn in _targets:
        setattr(mod, name, fn)


def uninstall():
    _patch_comp(False)
    for mod, name, _ in _targets:
        setattr(mod, name, _up[name])
