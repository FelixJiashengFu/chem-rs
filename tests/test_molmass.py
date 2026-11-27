"""chem_rs.molmass against molmass, field for field and bit for bit."""
import random

import numpy as np
import pytest

mm = pytest.importorskip("molmass")
from molmass.elements import ELEMENTS  # noqa: E402
from molmass.molmass import GROUPS  # noqa: E402

from chem_rs import molmass as rs  # noqa: E402

SYMS = [e.symbol for e in ELEMENTS]


def _isotopes(rnd):
    e = ELEMENTS[rnd.choice(SYMS)]
    return f"[{rnd.choice(list(e.isotopes))}{e.symbol}]"


def _piece(rnd, depth=0):
    r = rnd.random()
    if r < 0.45:
        s = rnd.choice(SYMS[:40] if rnd.random() < 0.8 else SYMS)
    elif r < 0.55:
        s = _isotopes(rnd)
    elif r < 0.65:
        s = rnd.choice(list(GROUPS))
    elif r < 0.70:
        s = rnd.choice(["D", "Ds", "Dy", "Db"])
    elif depth < 3:
        o, c = rnd.choice(["()", "[]", "{}", "<>"])
        s = o + "".join(_piece(rnd, depth + 1) for _ in range(rnd.randint(1, 3))) + c
    else:
        s = "C"
    if rnd.random() < 0.5:
        s += str(rnd.choice([2, 3, 4, 5, 6, 10, 12, 20]))
    return s


def random_formula(rnd, noisy):
    f = "".join(_piece(rnd) for _ in range(rnd.randint(1, 6)))
    if rnd.random() < 0.15:
        f = f"{rnd.randint(1, 5)}{rnd.choice(['', '*'])}{f}"
    if rnd.random() < 0.15:
        f += rnd.choice([".", "+", "*"]) + f"{rnd.randint(1, 9)}H2O"
    if rnd.random() < 0.2:
        f += rnd.choice(["+", "-", "2+", "3-", "_2+", "]", "++", "--", "_-", "+2", "-3", "2++"])
    if rnd.random() < 0.1:
        f = "[" + f + "]" + rnd.choice(["2-", "+", "3+", ""])
    if noisy and rnd.random() < 0.5:
        i = rnd.randrange(len(f) + 1)
        f = f[:i] + rnd.choice(list(" 0)(]x*+-.qJ:,1é")) + f[i:]
    if rnd.random() < 0.05:
        f = "  " + f + " "
    return f


def outcome(cls, f, **kw):
    """Everything observable about Formula(f): exceptions by type and text."""
    try:
        x = cls(f, **kw)
    except Exception as e:
        return ("init-error", type(e).__name__, str(e))
    res = [x.expanded, x.charge]
    try:
        res.append(list((k, list(v.items())) for k, v in x._elements.items()))
    except Exception as e:
        return res + [("elements-error", type(e).__name__, str(e))]
    for attr in ("formula", "empirical", "atoms", "gcd", "mass", "isotope", "monoisotopic_mass", "nominal_mass"):
        try:
            res.append(getattr(x, attr))
        except Exception as e:
            res.append((attr, type(e).__name__, str(e)))
    for kw2 in ({}, {"isotopic": False}):
        res.append(x.composition(**kw2).astuple())
    # upstream spectrum cost grows with the atom count; keep the suite fast
    spectra = ({}, {"min_fraction": 1e-6}, {"min_intensity": 0.5}) if x.atoms <= 400 else ({"min_fraction": 1e-4},)
    if x.atoms > 3000:
        spectra = ()
    for kw3 in spectra:
        try:
            res.append(x.spectrum(**kw3).astuple())
        except Exception as e:
            res.append(("spectrum", type(e).__name__, str(e)))
    return res


@pytest.mark.parametrize("seed", range(6))
def test_random_formulas_match(seed):
    rnd = random.Random(seed)
    bad = []
    for _ in range(400):
        f = random_formula(rnd, noisy=seed >= 3)
        a, b = outcome(rs.Formula, f), outcome(mm.Formula, f)
        if a != b:
            bad.append((f, a, b))
    assert not bad, bad[:2]


@pytest.mark.parametrize("f", [
    "", " ", "H2O", "h2o", "2H2O", "H2O2-", "[H2O]2-", "(H2O)", "()", "H0", "H01", "[13C]", "[12C]2H4", "13C", "C13",
    "[99C]", "Xx", "Ca(OH)2", "Ca(OH", "CaOH)2", "Ca(OH]2", "K4[Fe(CN)6]", "[Fe(CN)6]4-", "Fe(CN)6_4-", "[Fe+2]",
    "CuSO4.5H2O", "CuSO4*5H2O", "CuSO4+5H2O", "2*H2O", "H2O*2", "O2+12C", "+H", "H+", "H++", "H--", "H_+", "H_2+",
    "H]2+", "e-", "+", "-", "H2O-H", "D", "Dy", "DyD2", "Ds", "[2H]", "(C6H5)NH2.HCl", "Me3N", "PhOH", "Ph", "Tos",
    "C" * 300, "(" * 5 + "H" + ")" * 5, "H99999999999999999999999", "((CH2)100)100", "Valohp", "ATG", "AUG",
    "MAGIC", "peptide(GG)", "ssdna(AT)", "C:0.5,H:0.5", "C,H", "[UNK]", "<CH3>2", "{CH3}2", "C6H6\n", "H2O\x0b",
    "C 6 H 6", "[[2H]2O]", "[]", "[]2-", "_2-", "H1000000",
])
def test_edge_cases(f):
    assert outcome(rs.Formula, f) == outcome(mm.Formula, f)


def test_options_and_groups():
    for f in ["Me3N", "PhOH", "(COOH)2", "CuSO4.5H2O", "Valohp"]:
        for kw in ({"parse_groups": False}, {"parse_arithmetic": False}, {"parse_oligos": False},
                   {"groups": {"Me": "CH3", "Xyz": "C2H6"}}, {"groups": {}}, {"allow_empty": False}):
            assert outcome(rs.Formula, f, **kw) == outcome(mm.Formula, f, **kw), (f, kw)
    assert outcome(rs.Formula, "", allow_empty=False) == outcome(mm.Formula, "", allow_empty=False)


def test_arithmetic_and_api():
    a, b = rs.Formula("H2O"), mm.Formula("H2O")
    assert isinstance(a * 3, rs.Formula) and (a * 3).formula == (b * 3).formula
    assert (a + rs.Formula("NaCl")).formula == (b + mm.Formula("NaCl")).formula
    assert a == b and hash(a) == hash(b)
    assert a.mz == b.mz and a.moles(10.0) == b.moles(10.0)
    assert str(rs.Formula("C60").spectrum()) == str(mm.Formula("C60").spectrum())


def test_batch_mass():
    rnd = random.Random(42)
    fs = [random_formula(rnd, False) for _ in range(500)]
    ok = []
    for f in fs:
        try:
            ok.append((f, mm.Formula(f).mass, mm.Formula(f).monoisotopic_mass))
        except Exception:
            pass
    got = rs.batch_mass([f for f, _, _ in ok])
    assert np.array_equal(got, np.array([m for _, m, _ in ok]))
    got = rs.batch_mass([f for f, _, _ in ok], monoisotopic=True)
    assert np.array_equal(got, np.array([m for _, _, m in ok]))
    with pytest.raises(mm.FormulaError):
        rs.batch_mass(["H2O", "Xx"])
