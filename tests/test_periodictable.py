"""chem_rs.periodictable's parser against periodictable's pyparsing grammar."""
import random

import pytest

pt = pytest.importorskip("periodictable")
from periodictable import formulas as F  # noqa: E402

from chem_rs import periodictable as rs  # noqa: E402

SYMS = [e.symbol for e in pt.elements][1:]  # skip 'n'


def _iso(rnd, sym):
    el = pt.elements.symbol(sym)
    isos = list(el.isotopes)
    return f"[{rnd.choice(isos)}]" if isos else ""


def _part(rnd, depth=0):
    r = rnd.random()
    if r < 0.75 or depth > 1:
        sym = rnd.choice(SYMS[:30] if rnd.random() < 0.8 else SYMS)
        s = sym
        if rnd.random() < 0.15:
            s += _iso(rnd, sym)
        if rnd.random() < 0.1:
            s += rnd.choice(["{+}", "{2+}", "{-}", "{3-}", "{0+}", "{ 2+ }"])
    else:
        s = rnd.choice(["(", "( ", " ("]) + _composite(rnd, depth + 1) + rnd.choice([")", " )", ") "])
    if rnd.random() < 0.45:
        s += rnd.choice(["2", "3", "10", "0", "0.5", "1.0", ".5", "2.", "1", "12.25"] + (["05"] if rnd.random() < 0.1 else []))
    return s


def _composite(rnd, depth=0):
    out = []
    for _ in range(rnd.randint(1, 3)):
        g = "".join(_part(rnd, depth) for _ in range(rnd.randint(1, 3)))
        if rnd.random() < 0.2:
            g = rnd.choice(["2", "3", "0.5", "1"]) + g
        out.append(g)
    s = out[0]
    for g in out[1:]:
        s += rnd.choice(["", " ", "+", " + ", "  "]) + g
    return s


def random_formula(rnd, noisy):
    f = _composite(rnd)
    if rnd.random() < 0.2:
        f += rnd.choice(["@1", "@1.11", "@1n", "@2.5i", " @0.9", "@ 1", "@.5n"])
    if rnd.random() < 0.1:
        f = rnd.choice([" ", "\t"]) + f + rnd.choice([" ", "\n", ""])
    if noisy:
        i = rnd.randrange(len(f) + 1)
        f = f[:i] + rnd.choice(list("(){}[]+@.%/ 0q:Xx")) + f[i:]
    return f


def outcome(fn, s, **kw):
    try:
        x = fn(s, **kw)
    except Exception as e:
        return ("error", type(e).__name__, str(e))
    return (repr(x.structure), x.density, x.name, x.mass, x.charge)


@pytest.mark.parametrize("seed", range(6))
def test_random_formulas(seed):
    rnd = random.Random(seed)
    bad = []
    for _ in range(600):
        s = random_formula(rnd, noisy=seed >= 3)
        a, b = outcome(rs.formula, s), outcome(pt.formula, s)
        if a != b:
            bad.append((s, a, b))
    assert not bad, bad[:3]


@pytest.mark.parametrize("s", [
    "CaCO3+6H2O", "CaCO3 6H2O", "CaCO3(H2O)6", "(CaCO3(H2O)6)1", "CaCO[18]3+6H2O", "CaCO3+(3HO0.5)2", "H2O@1",
    "D2O@1n", "D2O@1.11", "Fe{3+}", "Fe[56]{2+}2", "O[ 18 ]", "Xx", "H[99]", "Fe{9+}", "H2O 0", "H0", "0H",
    "(H2O)0", "  H2O  ", "\tH2O\n", "H2O+", "+H2O", "H2O++NaCl", "()", "(H2O", "H2O)", "H2O@", "H2O@n", "H2O@1x",
    "H2O@1 n", "H.", "H.5", "H1.", "H01", "50 wt% H2O // D2O", "aa:RELEELNVPGEIVESLSSSEESITRINKKIEKFQSEEQQQTEDELQDKIHPFAQTQSLVYPFPGPIPNSLPQNIPPLTQTPVVVPPFLQPEVMGVSKVKEAMAPKHKEMPFPKYPVEPFTESQSLTLTDVENLHLPLPLLQSWMHQPHQPLPPTVMFPPQSVLSLSQSKVLPVPQKAVPYPQRDMPIQAFLLYQEPVLGPVRGPFPIIV",
    "5 nm Si // 3 nm SiO2", "H₂O", "H2O 2", "H2O ( NaCl ) 2", "( ( H ) )", "H99999999999999999999", "C" * 50,
    "NaCl@2.165", "Na Cl", "NaCl+", "U[235]{6+}F6",
])
def test_edge_cases(s):
    assert outcome(rs.formula, s) == outcome(pt.formula, s)


def test_kwargs_and_install():
    for kw in ({"density": 2.0}, {"natural_density": 1.5}, {"name": "water"}):
        assert outcome(rs.formula, "D2O", **kw) == outcome(pt.formula, "D2O", **kw)
    rs.install()
    try:
        a = pt.mix_by_weight("H2O", 30, "D2O", 70)
        assert F.parse_formula is rs.parse_formula
        rs.uninstall()
        b = pt.mix_by_weight("H2O", 30, "D2O", 70)
        assert repr(a.structure) == repr(b.structure) and a.density == b.density
    finally:
        rs.uninstall()
    assert F.parse_formula is rs._upstream_parse_formula
