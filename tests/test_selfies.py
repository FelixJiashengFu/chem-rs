"""chem_rs.selfies against the reference selfies package, string for string."""
import random

import numpy as np
import pytest

sf = pytest.importorskip("selfies")
from chem_rs import selfies as rs  # noqa: E402

from conftest import rdkit_corpus  # noqa: E402


def _ref(fn, *a):
    try:
        return ("ok", fn(*a))
    except (sf.EncoderError, sf.DecoderError) as e:
        return ("err", str(e))
    except Exception as e:  # upstream bugs (KeyError, AssertionError, ...)
        return ("exc", type(e).__name__)


@pytest.fixture(scope="module")
def corpus():
    return rdkit_corpus()


@pytest.mark.parametrize("preset", ["default", "octet_rule", "hypervalent"])
def test_encoder_matches_on_rdkit_corpus(corpus, preset):
    sf.set_semantic_constraints(preset)
    rs.set_semantic_constraints(preset)
    try:
        assert len(corpus) > 5000
        bad = []
        for s in corpus:
            r = _ref(sf.encoder, s)
            g = _ref(rs.encoder, s)
            if r != g:
                bad.append((s, r, g))
        assert not bad, f"{len(bad)} mismatches, first: {bad[:3]}"
    finally:
        sf.set_semantic_constraints("default")
        rs.set_semantic_constraints("default")


def test_decoder_roundtrip_matches(corpus):
    bad = []
    for s in corpus:
        try:
            enc = sf.encoder(s)
        except sf.EncoderError:
            continue
        if _ref(sf.decoder, enc) != _ref(rs.decoder, enc):
            bad.append(enc)
    assert not bad, bad[:3]


def _random_selfies(rnd, alphabet, n):
    return "".join(rnd.choice(alphabet) for _ in range(rnd.randint(1, n)))


@pytest.mark.parametrize("seed", range(4))
def test_decoder_matches_on_random_selfies(seed):
    """Random strings over the full robust alphabet plus odd symbols: the
    decoder must agree on every one, including the error cases."""
    rnd = random.Random(seed)
    alphabet = sorted(sf.get_semantic_robust_alphabet()) + [
        "[C@@H1]", "[13C]", "[Fe+2]", "[CH4]", "[CH9]", "[/C]", "[\\C]", "[-/Ring1]", "[\\/Ring2]",
        "[=Ring3]", "[#Branch3]", "[epsilon]", "[nop]", "[Xx]", "[Branch4]", "[Og]", "[O-1]", ".", "[NH3+1]",
    ]
    bad = []
    for _ in range(4000):
        s = _random_selfies(rnd, alphabet, 40)
        if _ref(sf.decoder, s) != _ref(rs.decoder, s):
            bad.append(s)
    assert not bad, bad[:3]


@pytest.mark.parametrize("seed", range(3))
def test_encoder_on_decoded_random_molecules(seed):
    """Decode random SELFIES (always valid molecules), then re-encode: this
    reaches ring/branch/stereo combinations the real corpus rarely has."""
    rnd = random.Random(100 + seed)
    alphabet = sorted(sf.get_semantic_robust_alphabet()) + ["[C@@H1]", "[C@H1]", "[/C]", "[\\C]", "[-/Ring1]", "[\\/Ring1]"]
    bad = []
    for _ in range(3000):
        smi = sf.decoder(_random_selfies(rnd, alphabet, 60))
        if not smi:
            continue
        if _ref(sf.encoder, smi) != _ref(rs.encoder, smi):
            bad.append(smi)
    assert not bad, bad[:3]


@pytest.mark.parametrize("smiles", [
    "", "C(", "C)", "C1CC", "C%1", "C=", "[C", "c1cccc1", "C1CC1C1", "C11", "C1C1", "c1ccccc1=", "C:C",
    "Cl:Cl", "[Fe]", "[NH4+]", "[O--]", "[13CH3:4]C", "N#N", "C$C", "*C", "C.C", ".C", "C..C", "[2H]C([2H])([2H])[2H]",
    "c1cc2ccc3cccc4ccc(c1)c2c34", "o1cccc1", "[se]1cccc1", "B1=CC=CC=C1", "[nH]1cccc1", "n1cccc1",
    "C[S+](C)(C)(C)(C)C", "FC(F)(F)(F)F", "C/C=C\\C", "C/C=C/1.C1", "F/C=C/C/C=C\\C", "[C@@H]1(F)CC1",
    "N[C@@H](C)C(=O)O", "C[C@]12CC[C@H]1C2", "é",
])
def test_encoder_edge_cases(smiles):
    for strict in (True, False):
        assert _ref(rs.encoder, smiles, strict) == _ref(sf.encoder, smiles, strict), smiles


@pytest.mark.parametrize("selfies", [
    "", "[C", "[C][", "[C]x[O]", "[C][C][Ring1][Ring1]", "[Branch1][C]", "[C][Branch1]", "[C][=Branch3][C][C][C]",
    "[O][=C][Ring1][Ring1]", "[C][C][C][C][Ring1][Ring2]", "[C].[C][Ring1][C]", "[CH4][C]", "[C][CH4][C]",
    "[F][F][F]", "[13C@@H1][O]", "[C][#C][#C]", "[nop][C][nop]", "[C][epsilon][O]", "[Hs][C]",
])
def test_decoder_edge_cases(selfies):
    assert _ref(rs.decoder, selfies) == _ref(sf.decoder, selfies), selfies


def test_custom_constraints():
    c = sf.get_preset_constraints("default")
    c.update({"C": 3, "Fe": 2, "Fe+2": 4, "I-1": 0})
    sf.set_semantic_constraints(c)
    rs.set_semantic_constraints(c)
    try:
        for s in ["CCC", "C=C", "[Fe](C)C", "[Fe+2](C)(C)(C)C", "C[I-]", "C(C)(C)C"]:
            assert _ref(rs.encoder, s) == _ref(sf.encoder, s)
        for s in ["[C][=C][=C]", "[Fe+2][C][Branch1][C][C][C]", "[I-1][C]"]:
            assert _ref(rs.decoder, s) == _ref(sf.decoder, s)
    finally:
        sf.set_semantic_constraints("default")
        rs.set_semantic_constraints("default")
    with pytest.raises(ValueError):
        rs.set_semantic_constraints({"C": 4})
    with pytest.raises(ValueError):
        rs.set_semantic_constraints({"?": 8, "Xy": 1})
    with pytest.raises(ValueError):
        rs.set_semantic_constraints({"?": 8, "C": -1})
    assert rs.get_semantic_robust_alphabet() == sf.get_semantic_robust_alphabet()


def test_attribute_and_batch(corpus):
    s = "C[C@H](N)C(=O)O"
    assert rs.encoder(s, attribute=True) == sf.encoder(s, attribute=True)
    items = corpus[:2000]
    ref = []
    for x in items:
        try:
            ref.append(sf.encoder(x))
        except sf.EncoderError:
            ref.append(None)
    assert rs.encoder_batch(items, errors="none") == ref
    enc = [r for r in ref if r]
    assert rs.decoder_batch(enc) == [sf.decoder(e) for e in enc]


def test_utils(corpus):
    enc = [sf.encoder(x) for x in corpus[:500] if _ref(sf.encoder, x)[0] == "ok"]
    alpha = sf.get_alphabet_from_selfies(enc)
    assert rs.get_alphabet_from_selfies(enc) == alpha
    vocab = {s: i for i, s in enumerate(sorted(alpha | {"[nop]"}))}
    for e in enc[:50]:
        assert rs.len_selfies(e) == sf.len_selfies(e)
        assert list(rs.split_selfies(e)) == list(sf.split_selfies(e))
        assert rs.selfies_to_encoding(e, vocab, 80) == sf.selfies_to_encoding(e, vocab, 80)
    assert rs.batch_selfies_to_flat_hot(enc[:20], vocab, 90) == sf.batch_selfies_to_flat_hot(enc[:20], vocab, 90)
    arr = rs.batch_selfies_to_labels(enc, vocab, 10)
    L = max(10, max(sf.len_selfies(e) for e in enc))
    assert arr.shape == (len(enc), L) and arr.dtype == np.int64
    for row, e in zip(arr, enc):
        assert list(row) == sf.selfies_to_encoding(e, vocab, L, "label")
