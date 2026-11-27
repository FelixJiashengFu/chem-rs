"""chem_rs.pyteomics against Pyteomics: exact (repr-level) equality."""
import random
import warnings

import numpy as np
import pytest

pyteomics = pytest.importorskip("pyteomics")
from pyteomics import achrom, electrochem as ec, mass  # noqa: E402
from pyteomics.mass import mass as mm  # noqa: E402

from chem_rs import pyteomics as rp  # noqa: E402

STD = "ACDEFGHIKLMNPQRSTVWY"
ODD = "BJOUXZ"


def seqs(seed, n=300, noisy=False):
    rnd = random.Random(seed)
    out = []
    for _ in range(n):
        L = rnd.choice([1, 2, 3, 5, 8, 12, 20, 40, 80])
        alpha = STD + (ODD if rnd.random() < 0.2 else "")
        s = "".join(rnd.choice(alpha) for _ in range(L))
        if noisy and rnd.random() < 0.3:
            i = rnd.randrange(len(s) + 1)
            s = s[:i] + rnd.choice(["p", "ox", "-", "H-", "-OH", "1", " ", "é", "a"]) + s[i:]
        out.append(s)
    return out


def outcome(f, *a, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            r = f(*a, **k)
        except Exception as e:  # noqa: BLE001
            return ("err", type(e).__name__, str(e)), [str(x.message) for x in w]
    return (type(r).__name__, repr(r)), [str(x.message) for x in w]


def same_fn(fast, slow, calls):
    bad = []
    for a, k in calls:
        x, y = outcome(fast, *a, **k), outcome(slow, *a, **k)
        if x != y:
            bad.append((a, k, x, y))
    assert not bad, bad[:3]


# ---------------------------------------------------------------- Composition / calculate_mass

def comp_state(c):
    return type(c).__mro__[1].__name__ if type(c) is rp.Composition else type(c).__name__, list(c.items())


@pytest.mark.parametrize("seed", range(4))
def test_composition(seed):
    for s in seqs(seed, noisy=seed >= 2):
        for kw in [{}, {"ion_type": "b"}, {"ion_type": "y"}, {"ion_type": "M-H2O"}]:
            try:
                a = list(rp.Composition(s, **kw).items())
            except Exception as e:  # noqa: BLE001
                a = ("err", type(e).__name__, str(e))
            try:
                b = list(mm.Composition(s, **kw).items())
            except Exception as e:  # noqa: BLE001
                b = ("err", type(e).__name__, str(e))
            assert a == b, (s, kw)
            try:
                b2 = list(mm.Composition(sequence=s, **kw).items())
                a2 = list(rp.Composition(sequence=s, **kw).items())
            except Exception as e:  # noqa: BLE001
                continue
            assert a2 == b2


def test_composition_custom_aa_comp():
    aa = dict(mm.std_aa_comp)
    aa["C"] = mm.Composition({"H": 8, "C": 5, "S": 1, "O": 2, "N": 2})  # carbamidomethyl
    aa["K"] = mm.Composition({"H": 12, "C[13]": 6, "N[15]": 2, "O": 1})  # SILAC heavy
    aa["G"] = mm.Composition({"H": 0, "C": 2, "O": 1, "N": 1})
    for s in seqs(7) + ["CKG", "GGG", "KKKK"]:
        for kw in [{}, {"ion_type": "b"}]:
            assert outcome(lambda: list(rp.Composition(s, aa_comp=aa, **kw).items())) == \
                outcome(lambda: list(mm.Composition(s, aa_comp=aa, **kw).items()))
            for mkw in [{}, {"average": True}, {"charge": 2}, {"charge": -1}, {"charge": 3, "charge_carrier": "Na+"}]:
                assert outcome(rp.calculate_mass, s, aa_comp=aa, **kw, **mkw) == \
                    outcome(mm.calculate_mass, s, aa_comp=aa, **kw, **mkw)


@pytest.mark.parametrize("seed", range(3))
def test_calculate_mass(seed):
    calls = []
    for s in seqs(10 + seed, n=150, noisy=seed == 2):
        calls += [((s,), {}), ((), {"sequence": s}), ((s,), {"average": True}), ((s,), {"charge": 2}),
                  ((s,), {"charge": -2, "absolute": False}), ((s,), {"ion_type": "y", "charge": 1}),
                  ((s,), {"charge": 2, "charge_carrier": "NH4+"}), ((), {"formula": "H2O"})]
    same_fn(rp.calculate_mass, mm.calculate_mass, calls)


@pytest.mark.parametrize("kw", [{}, {"average": True}, {"charge": 2}, {"charge": -3}, {"ion_type": "b", "charge": 1},
                                {"ion_type": "z+1", "charge": 2}, {"charge": 2, "charge_carrier": "Fe+2"},
                                {"charge": 4, "charge_carrier": {"Na": 1, "H+": 1}}])
def test_calculate_mass_batch(kw):
    ss = seqs(20, n=400, noisy=True)
    ref = []
    for s in ss:
        try:
            ref.append(mm.calculate_mass(sequence=s, **kw))
        except Exception:  # noqa: BLE001
            ref.append("err")
    good = [s for s, r in zip(ss, ref) if r != "err"]
    want = [r for r in ref if r != "err"]
    got = rp.calculate_mass_batch(good, **kw)
    assert got.tolist() == want


def test_batch_custom_tables():
    aa = dict(mm.std_aa_comp)
    aa["K"] = mm.Composition({"H": 12, "C[13]": 6, "N[15]": 2, "O": 1})
    ss = [s for s in seqs(21, n=200) if not set(s) & set(ODD)]
    for kw in [{}, {"average": True}, {"charge": 2}]:
        assert rp.calculate_mass_batch(ss, aa_comp=aa, **kw).tolist() == \
            [mm.calculate_mass(sequence=s, aa_comp=aa, **kw) for s in ss]


# ---------------------------------------------------------------- fast_mass / fast_mass2

@pytest.mark.parametrize("kw", [dict(), dict(charge=2), dict(ion_type="b", charge=1), dict(ion_type="y", charge=-2),
                                dict(charge=-1, absolute=False), dict(ion_type="c")])
def test_fast_mass_batches(kw):
    ss = [s for s in seqs(30, n=500) if not set(s) & set("BXZ")]
    ion_type, charge = kw.pop("ion_type", None), kw.pop("charge", None)
    assert rp.fast_mass_batch(ss, ion_type, charge, **kw).tolist() == [mm.fast_mass(s, ion_type, charge, **kw) for s in ss]
    assert rp.fast_mass2_batch(ss, ion_type, charge, **kw).tolist() == \
        [mm.fast_mass2(s, ion_type, charge, **kw) for s in ss]


def test_fast_mass2_dropin():
    calls = []
    for s in seqs(31, n=200, noisy=True):
        calls += [((s,), {}), ((s, "b", 2), {}), ((s,), {"charge": 1}), ((s, "q"), {}), ((s, "z+1", 2), {})]
    same_fn(rp.fast_mass2, mm.fast_mass2, calls)


def test_neumaier_sum_matters():
    # A sequence where naive left-to-right summation differs from sum().
    aa = {"A": 1e16, "G": 1.0, "V": -1e16}
    s = "AGV"
    assert rp.fast_mass_batch([s], aa_mass=aa)[0] == mm.fast_mass(s, aa_mass=aa)


# ---------------------------------------------------------------- fragments

@pytest.mark.parametrize("kw", [dict(), dict(maxcharge=3), dict(ion_types=("a", "b", "c", "x", "y", "z"), maxcharge=2),
                                dict(ion_types=("b-H2O", "y-NH3", "z+1")), dict(ion_types=("q",))])
def test_fragment_series(kw):
    calls = [((s,), kw) for s in seqs(40, n=120, noisy=True)] + [(("PEP[+15.995]TIDE",), kw), (("A",), kw)]

    def norm(f):
        def g(*a, **k):
            r = f(*a, **k)
            return {ion: [(n, repr(v), type(v).__name__) for n, v in d.items()] for ion, d in r.items()}
        return g
    same_fn(norm(rp.fragment_series), norm(mm.fragment_series), calls)


# ---------------------------------------------------------------- charge / pI

PKS = [{}, {"pK": ec.pK_sillero}, {"pK": ec.pK_dawson}, {"pK": ec.pK_rodwell},
       {"pK_nterm": ec.pK_nterm_bjellqvist, "pK_cterm": ec.pK_cterm_bjellqvist, "pK": ec.pK_bjellqvist},
       {"pK": {"K": [(10.5, 1)], "D": [(3.9, -1), (8.0, -1)]}}]


@pytest.mark.parametrize("kw", PKS)
def test_pI(kw):
    calls = [((s,), kw) for s in seqs(50, n=200, noisy=True)]
    calls += [((s, (2.0, 12.0), 0.001), kw) for s in seqs(51, n=50)]
    calls += [(("PEPTIDE", (0, 14)), kw)]
    same_fn(rp.pI, ec.pI, calls)
    ss = [s for s in seqs(52, n=200)]
    assert rp.pI_batch(ss, **kw).tolist() == [ec.pI(s, **kw) for s in ss]


@pytest.mark.parametrize("kw", PKS)
def test_charge(kw):
    calls = []
    for s in seqs(60, n=150, noisy=True):
        calls += [((s, 7.0), kw), ((s, [2.0, 7.4, 11.0]), kw), ((s, 7), kw), ((s, (1.5,)), kw)]
    same_fn(rp.charge, ec.charge, calls)
    ss = seqs(61, n=200)
    phs = [1.0, 4.5, 7.0, 13.9]
    assert rp.charge_batch(ss, phs, **kw).tolist() == [ec.charge(s, phs, **kw) for s in ss]
    assert rp.charge_batch(ss, 7.0, **kw).tolist() == [ec.charge(s, 7.0, **kw) for s in ss]


def test_charge_no_groups():
    assert outcome(rp.charge, "GGG", 7.0, pK={}) == outcome(ec.charge, "GGG", 7.0, pK={})
    assert outcome(rp.pI, "GGG", pK={}) == outcome(ec.pI, "GGG", pK={})


# ---------------------------------------------------------------- retention time

RCS = [achrom.RCs_guo_ph7_0, achrom.RCs_guo_ph2_0, achrom.RCs_meek_ph7_4, achrom.RCs_browne_tfa,
       achrom.RCs_yoshida, achrom.RCs_zubarev, {"aa": {"A": 1.5, "G": 2, "K": -0.25, "H-": 0.0, "-OH": 0.0},
                                               "lcp": -0.21, "const": 3}]


@pytest.mark.parametrize("rc", range(len(RCS)))
def test_calculate_RT(rc):
    RC = RCS[rc]
    calls = [((s, RC), {}) for s in seqs(70, n=200, noisy=True)] + [(("AGK", RC), {}), (("", RC), {})]
    same_fn(rp.calculate_RT, achrom.calculate_RT, calls)
    ok = []
    for s in seqs(71, n=300):
        try:
            achrom.calculate_RT(s, RC)
            ok.append(s)
        except Exception:  # noqa: BLE001
            pass
    assert rp.calculate_RT_batch(ok, RC).tolist() == [achrom.calculate_RT(s, RC) for s in ok]


# ---------------------------------------------------------------- install

def test_install_roundtrip():
    s = "PEPTIDEKRCH"
    ref = (mass.calculate_mass(sequence=s, charge=2), mass.fast_mass2(s), ec.pI(s), ec.charge(s, 7.0),
           achrom.calculate_RT(s, achrom.RCs_guo_ph7_0), repr(mass.fragment_series(s)),
           list(mass.Composition(s).items()))
    rp.install()
    try:
        assert mm.Composition._from_sequence is not rp._up["_from_sequence"]
        got = (mass.calculate_mass(sequence=s, charge=2), mass.fast_mass2(s), ec.pI(s), ec.charge(s, 7.0),
               achrom.calculate_RT(s, achrom.RCs_guo_ph7_0), repr(mass.fragment_series(s)),
               list(mass.Composition(s).items()))
    finally:
        rp.uninstall()
    assert got == ref
    assert mm.Composition._from_sequence is rp._up["_from_sequence"] and ec.pI is rp._up["pI"]


def test_numpy_scalars_fall_back():
    for ph in [np.float64(7.0), np.array([3.0, 7.0])]:
        assert outcome(rp.charge, "PEPTIDE", ph) == outcome(ec.charge, "PEPTIDE", ph)
