"""chem_rs.pyvalem against pyvalem.formula."""
import math
import random

import pytest

pv = pytest.importorskip("pyvalem.formula")
from pyvalem.atom_data import element_symbols  # noqa: E402

from chem_rs import pyvalem as rs  # noqa: E402

ELS = list(element_symbols)
COMMON = ["C", "H", "O", "N", "S", "P", "Cl", "F", "Br", "Na", "Fe", "Cu", "Ar", "Tc", "Ds", "Db"]
ISO = ["(2H)", "(13C)", "(14N)", "(16O)", "(18O)", "(235U)", "(99Tc)", "(1H)", "(4He)", "(999C)", "D", "T"]
PREFIX = ["cis", "trans", "n", "i", "t", "sec", "neo", "o", "m", "p", "ortho", "meta", "para", "D", "L",
          "(+)", "(-)", "(±)", "(R)", "(S)", "(E)", "(Z)", "α", "β", "γ", "Δ", "Λ", "s", "a", "c", "l",
          "1", "2", "1,1", "1,2,3", "12", "cisx", "q"]


def frag(rnd):
    s = ""
    for _ in range(rnd.randint(1, 4)):
        r = rnd.random()
        s += rnd.choice(COMMON) if r < 0.7 else rnd.choice(ISO) if r < 0.85 else rnd.choice(ELS)
        if rnd.random() < 0.45:
            s += rnd.choice(["2", "3", "4", "10", "x", "1", "0", "02"])
    if rnd.random() < 0.08:
        s += "·"
    if rnd.random() < 0.15:
        s += rnd.choice(["+", "-", "+2", "-3", "+10"])
    return s


def gen(rnd, noisy=False):
    s = ""
    if rnd.random() < 0.2:
        for _ in range(rnd.randint(1, 3)):
            s += rnd.choice(PREFIX) + "-"
    for k in range(rnd.randint(1, 3)):
        if k and rnd.random() < 0.3:
            s += "."
        if rnd.random() < 0.3:
            pre = rnd.choice(["", "", "2", "3", "x"])
            post = rnd.choice(["", "2", "3", "x", "12"])
            s += pre + "(" + frag(rnd) + ")" + post
        else:
            s += rnd.choice(["", "", "", "2", "x", "5"]) + frag(rnd)
    if rnd.random() < 0.1:
        s += rnd.choice(["+", "-", "+2", "-4"])
    if noisy and rnd.random() < 0.6:
        i = rnd.randrange(len(s) + 1)
        s = s[:i] + rnd.choice(list("()+-.·x1 ,é") + ["++", "-+", "hv"]) + s[i:]
    return s


def state(cls, s):
    try:
        f = cls(s)
    except Exception as e:
        return ("error", type(e).__name__, str(e))
    d = dict(vars(f))
    d["atoms"] = sorted((repr(a), id(a)) for a in f.atoms)
    d["atom_stoich"] = (type(f.atom_stoich).__name__, list(f.atom_stoich.items()))
    d["types"] = {k: type(v).__name__ for k, v in vars(f).items()}
    for k in ("rmm", "mass"):
        v = d[k]
        d[k] = v.hex() if isinstance(v, float) else v
    return d, repr(f), hash(f), f.stoichiometric_formula("hill"), f.stoichiometric_formula()


FIXED = ["H2O", "CH4", "H2O+", "(14N)(1H)3", "Fe(CN)6-3", "CuSO4.5H2O", "CuSO4.xH2O", "(H2O)2+", "CH3·",
         "L-CH3CH(NH2)CO2H", "ortho-C6H4(CH3)2", "W+42", "(2H)(3H)+", "Ar", "Argon", "HD", "DH", "H(2H)",
         "1,1-C2H4Cl2", "1-1-C2H4Cl2", "cis-C2H2Cl2", "(+)-C10H16", "(±)-C3H6O3", "Δ-C10H16", "α-C6H12O6",
         "e", "e-", "e+", "hv", "hν", "M", "CFx", "(CH2)x", "D2O", "T2", "D-", "D-C3H7NO2", "Tc", "Pm2O3",
         "NH2+CH3CHO2-", "(NH2+)CH3CHO2-", "Li+2-", "(H2O+)2+", "2(OH)", "3(HO2+)", "2NH3", "xH2O", "(OH)x+",
         "(999C)", "C1000000000000000000000", "C9223372036854775807", "(13C)H4", "C2H5OH.H2O", "C.H",
         "CH2(OH)", "Na+.Cl-", "(Na+)(Cl-)", "C2H4·+", "(CH3·)2", "n-C4H10", "nC4H10", "sec-C4H9OH",
         "s-C4H9", "p-C6H4", "para-C6H4Cl2", "a-B", "1,2,3-C3H5", "12-C", "02", "", "(", "Hs", "Og+",
         "C+0", "H-1", "(C2H4)x-", "x(C2H4)2", "1(CH)2", "1C", "cis", "CO2·-", "Q", "Ds", "D(2H)"]


@pytest.mark.parametrize("s", FIXED)
def test_fixed(s):
    assert state(rs.Formula, s) == state(pv.Formula, s)


@pytest.mark.parametrize("seed", range(20))
def test_fuzz(seed):
    rnd = random.Random(seed)
    n_fast = 0
    for _ in range(300):
        s = gen(rnd, noisy=seed % 2 == 1)
        assert state(rs.Formula, s) == state(pv.Formula, s), s
        n_fast += rs._rs.parse(s) is not None
    if seed % 2 == 0:
        assert n_fast > 60


def test_install_reaction():
    from pyvalem.reaction import Reaction
    from pyvalem.stateful_species import StatefulSpecies
    txt = ["CH4 + 2O2 -> CO2 + 2H2O", "e- + Ar -> Ar+ + 2e-", "C2H6 + hv -> CH3· + CH3·"]
    ref = [repr(Reaction(t)) for t in txt] + [repr(StatefulSpecies("H2O v1=1"))]
    rs.install()
    try:
        assert pv.Formula._parse_formula is rs._fast_parse
        got = [repr(Reaction(t)) for t in txt] + [repr(StatefulSpecies("H2O v1=1"))]
    finally:
        rs.uninstall()
    assert got == ref


def test_parse_batch_and_mass():
    rnd = random.Random(7)
    xs = [gen(rnd) for _ in range(400)]
    good = []
    for s in xs:
        try:
            good.append((s, pv.Formula(s)))
        except Exception:
            pass
    got = rs.parse_batch([s for s, _ in good])
    for (s, ref), f in zip(good, got):
        assert state(type(ref), s) == state(lambda _s, f=f: f, s)
    m = rs.batch_mass([s for s, _ in good])
    for (s, ref), v in zip(good, m):
        if ref.rmm is None:
            assert math.isnan(v)
        else:
            assert v == ref.rmm
