"""chem_rs.chemlib against chemlib."""
import random

import pytest

ch = pytest.importorskip("chemlib")
from chemlib import chemistry as _ch  # noqa: E402
from chemlib.parse import parse_formula as up_parse  # noqa: E402

from chem_rs import chemlib as rs  # noqa: E402

SYMS = ["C", "H", "O", "N", "Cl", "Na", "Fe", "S", "P", "Cu", "Xx", "Q", "Zz"]


def gen(rnd, depth=0):
    s = ""
    for _ in range(rnd.randint(1, 4)):
        if rnd.random() < 0.2 and depth < 2:
            s += "(" + gen(rnd, depth + 1) + ")" + rnd.choice(["", "2", "3", "0", "12"])
        else:
            s += rnd.choice(SYMS)
            if rnd.random() < 0.5:
                s += rnd.choice(["2", "3", "0", "10", "007"])
    if rnd.random() < 0.3:
        i = rnd.randrange(len(s) + 1)
        s = s[:i] + rnd.choice(list("()()a1 \n+-₂") + ["(\n)", ")("]) + s[i:]
    return s


def outcome(f, *a):
    try:
        r = f(*a)
    except Exception as e:
        return ("error", type(e).__name__, str(e))
    return r


def cstate(cls, s):
    def go():
        c = cls(s)
        els = [(type(e).__name__, e.properties, {k: (v, type(v)) for k, v in vars(e).items() if k != "properties"})
               for e in c.elements]
        return repr((c.occurences, list(c.occurences), c.formula, c.coefficient, els, c.molar_mass()))
    return outcome(go)


@pytest.mark.parametrize("seed", range(10))
def test_parse_fuzz(seed):
    rnd = random.Random(seed)
    for _ in range(1000):
        s = gen(rnd)
        a, b = outcome(rs.parse_formula, s), outcome(up_parse, s)
        assert a == b and list(a) == list(b), s


@pytest.mark.parametrize("seed", range(4))
def test_compound_fuzz(seed):
    rnd = random.Random(100 + seed)
    for _ in range(40):
        s = gen(rnd)
        a, b = cstate(rs.Compound, s), cstate(_ch.Compound, s)
        assert a == b, s


@pytest.mark.parametrize("s", ["C6H12O6", "H2O", "Fe2(SO4)3", "(C(OH)2)3", "C₆H₁₂O₆", "", "()", "Xx2", "NaCl", "Ca(OH)2"])
def test_fixed(s):
    assert cstate(rs.Compound, s) == cstate(_ch.Compound, s)


def test_element():
    for s in ["Fe", "H", "Og", "Xx", 5]:
        a = outcome(lambda: repr(vars(rs.Element(s))))
        b = outcome(lambda: repr(vars(_ch.Element(s))))
        assert a == b
    e1, e2 = rs.Element("Fe"), rs.Element("Fe")
    assert e1.properties is not e2.properties


def test_install_reaction():
    txt = "C6H12O6 + O2 --> CO2 + H2O"
    r0 = _ch.Reaction.by_formula(txt); r0.balance()
    rs.install()
    try:
        r1 = _ch.Reaction.by_formula(txt); r1.balance()
        c1 = _ch.Combustion("C3H8")
    finally:
        rs.uninstall()
    assert r1.formula == r0.formula and r1.is_balanced
    assert c1.formula == _ch.Combustion("C3H8").formula


def test_batch_molar_mass():
    rnd = random.Random(5)
    xs = [gen(rnd) for _ in range(300)]
    good = []
    for s in xs:
        try:
            good.append((s, _ch.Compound(s).molar_mass()))
        except Exception:
            pass
    m = rs.batch_molar_mass([s for s, _ in good])
    assert [float(x) for x in m] == [float(v) for _, v in good]
