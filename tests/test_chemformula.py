"""chem_rs.chemformula against chemformula."""
import random

import pytest

cf = pytest.importorskip("chemformula")
from chemformula import config  # noqa: E402
from chemformula.elements import get_valid_element_symbols  # noqa: E402

from chem_rs import chemformula as rs  # noqa: E402

SYMS = get_valid_element_symbols() + ["D", "T", "Xx", "Q"]


def gen(rnd, depth=0, noisy=False):
    out = ""
    for _ in range(rnd.randint(1, 4)):
        if rnd.random() < 0.25 and depth < 3:
            o, c = rnd.choice(["()", "[]", "{}", "(]", "[}"])
            out += o + gen(rnd, depth + 1, noisy) + c
        else:
            out += rnd.choice(SYMS[:40] if rnd.random() < 0.85 else SYMS)
        if rnd.random() < 0.5:
            out += str(rnd.choice([1, 2, 3, 4, 6, 10, 12, 0]))
        if rnd.random() < 0.08:
            out += rnd.choice([" ", ".", "*", " . ", "\t"])
    if noisy and rnd.random() < 0.6:
        i = rnd.randrange(len(out) + 1)
        out = out[:i] + rnd.choice(list("()[]{}ab1 é*.-+x")) + out[i:]
    return out


def outcome(cls, s, charge=0):
    try:
        x = cls(s, charge)
    except Exception as e:
        return ("error", type(e).__name__, str(e))
    return (list(x.element.items()), x.formula_weight, list(x.mass_fraction.items()), str(x.hill_formula),
            str(x.sum_formula), x.charge, x.is_radioactive, x.contains_isotopes, x.latex, x.unicode, x.html)


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("iso", [False, True])
def test_random(seed, iso):
    config.AllowHydrogenIsotopes = iso
    try:
        rnd = random.Random(seed)
        bad = []
        for _ in range(500):
            s = gen(rnd, noisy=seed >= 3)
            ch = rnd.choice([0, 0, 1, -2])
            a, b = outcome(rs.ChemFormula, s, ch), outcome(cf.ChemFormula, s, ch)
            if a != b:
                bad.append((s, a, b))
        assert not bad, bad[:2]
    finally:
        config.AllowHydrogenIsotopes = False


@pytest.mark.parametrize("s", ["", "()", "H)(", "((H)", "H2O)))", "A)))H", "H0", "C0H0", "hh", "Hh2", "H2O*5",
                               "H 2 O", "H99999999999999999999", "(H2O)99999999999999999999", "é", "H₂O", "[Fe(CN)6]",
                               "C6H5-CH3", "Na+", "D2O", "HTO"])
def test_edges(s):
    assert outcome(rs.ChemFormula, s) == outcome(cf.ChemFormula, s)


def test_arithmetic():
    a, b = rs.ChemFormula("H2O"), rs.ChemFormula("NaCl")
    ua, ub = cf.ChemFormula("H2O"), cf.ChemFormula("NaCl")
    assert isinstance(a + b, rs.ChemFormula) and str((a + b).hill_formula) == str((ua + ub).hill_formula)
    assert str((3 * a).sum_formula) == str((3 * ua).sum_formula)
    assert str(((a + b) - b).sum_formula) == str(((ua + ub) - ub).sum_formula)
    assert a == ua and (a < b) == (ua < ub)
