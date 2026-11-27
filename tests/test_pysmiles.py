"""chem_rs.pysmiles against pysmiles (graph identity, attribute for attribute)."""
import logging
import random

import pytest

pysmiles = pytest.importorskip("pysmiles")
nx = pytest.importorskip("networkx")
from pysmiles import smiles_helper as sh  # noqa: E402

from chem_rs import pysmiles as rp  # noqa: E402
from conftest import rdkit_corpus  # noqa: E402


def gstate(g):
    return ([(n, [(k, repr(v), type(v).__name__) for k, v in d.items()]) for n, d in g.nodes(data=True)],
            [(u, v, [(k, repr(v2), type(v2).__name__) for k, v2 in d.items()]) for u, v, d in g.edges(data=True)],
            [list(g._adj[n]) for n in g], dict(g.graph))


def outcome(f, s, caplog=None, **kw):
    try:
        g = f(s, **kw)
    except Exception as e:
        return ("error", type(e).__name__, str(e))
    return gstate(g)


HARD = ["c1ccccc1", "C1=CC=CC=C1", "c12ccccc1[nH]cc2", "c1cc*cc1", "c1**c1", "c1**1", "c1ccccc1.c1ccccc1", "c.c",
        "c1ccc2c(c1)ccc1ccccc12", "c1cccc1", "c1ccc2cc3ccccc3cc2c1", "c1cc2ccc3cccc4ccc(c1)c2c34",
        "C1=CC2=CC=CC=CC2=C1", "c1ccc2ccccccc2c1", "o1cccc1", "c1ccsc1", "n1ccccc1", "[nH]1cccc1", "c1cncnc1",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "c1ccc2[nH]ccc2c1", "C1=CC=C1", "c1ccc1", "c1cc1", "[cH-]1cccc1",
        "c1ccc(cc1)-c1ccccc1", "c1ccccc1c1ccccc1", "*1*****1", "c1ccc*1", "C1=C*=CC=C1", "c1ccccc1*", "***",
        "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41",
        "B1=CC=CC=C1", "c1cc[se]c1", "c1cc[as]cc1", "c1ccccc1=O", "C=1C=CC=CC=1", "c1ccccc1C(=O)[O-]",
        "c1ccc2c(c1)c1ccccc1c1ccccc21", "c1cc2cccc3c4cccc5cccc(c(c1)c23)c54", "[2H]c1ccccc1", "c1ccc[c]1",
        "C1=CC=CC=C1C2=CC=CC=C2", "c1ccc-2c(c1)-c1ccccc-21", "N1C=CC=C1", "c1cnc[nH]1", "O=c1cc[nH]cc1",
        "c1ccc2c(c1)oc1ccccc12", "C1CCCCC1", "CCO", "[Fe]", "[O-][n+]1ccccc1", "c1ccn2cccc2c1", "c1c2ccccc2cc3ccccc13"]


@pytest.mark.parametrize("s", HARD)
@pytest.mark.parametrize("strict", [True, False])
def test_hard(s, strict):
    assert outcome(rp.read_smiles, s, strict=strict) == outcome(pysmiles.read_smiles, s, strict=strict)


def test_corpus():
    n = 0
    for s in rdkit_corpus(n_random=1):
        a = outcome(rp.read_smiles, s)
        b = outcome(pysmiles.read_smiles, s)
        assert a == b, s
        n += 1
    assert n > 1000


def test_corpus_nonstrict_explicit_h():
    for i, s in enumerate(rdkit_corpus(n_random=0)):
        if i % 3:
            continue
        kw = dict(strict=False, explicit_hydrogen=True, zero_order_bonds=bool(i % 2))
        assert outcome(rp.read_smiles, s, **kw) == outcome(pysmiles.read_smiles, s, **kw), s


def _mutate(rnd, s):
    for _ in range(rnd.randint(1, 3)):
        i = rnd.randrange(len(s) + 1)
        op = rnd.random()
        if op < 0.4 and i < len(s):
            ch = s[i]
            s = s[:i] + (ch.lower() if ch.isupper() else ch.upper()) + s[i + 1:]
        elif op < 0.7:
            s = s[:i] + rnd.choice(["c", "n", "*", "=", "o", "[nH]", "s", "C", "1", "2"]) + s[i:]
        elif i < len(s):
            s = s[:i] + s[i + 1:]
    return s


@pytest.mark.parametrize("seed", range(4))
def test_mutated_corpus(seed, caplog):
    """Damaged SMILES: invalid aromaticity, wildcards, odd rings; strict and not."""
    rnd = random.Random(seed)
    corpus = rdkit_corpus(n_random=0)
    for _ in range(600):
        s = _mutate(rnd, rnd.choice(corpus))
        strict = rnd.random() < 0.5
        with caplog.at_level(logging.WARNING):
            caplog.clear()
            a = outcome(rp.read_smiles, s, strict=strict)
            la = [r.getMessage() for r in caplog.records]
            caplog.clear()
            b = outcome(pysmiles.read_smiles, s, strict=strict)
            lb = [r.getMessage() for r in caplog.records]
        assert a == b, s
        assert la == lb, s


def test_direct_call_on_custom_graph():
    rnd = random.Random(3)
    for _ in range(200):
        n = rnd.randint(3, 14)
        g = nx.Graph()
        keys = rnd.sample(range(0, 200), n)
        for k in keys:
            g.add_node(k, element=rnd.choice(["C", "C", "N", "O", "*", "S"]), aromatic=rnd.random() < 0.8,
                       hcount=rnd.choice([0, 0, 1]))
        for _ in range(rnd.randint(n, 2 * n)):
            u, v = rnd.sample(keys, 2)
            g.add_edge(u, v, order=rnd.choice([1, 1, 1.5, 2, 0]))
        g1, g2 = g.copy(), g.copy()
        a = outcome(lambda _: (rp.correct_aromatic_rings(g1, strict=False), g1)[1], None)
        b = outcome(lambda _: (sh.correct_aromatic_rings(g2, strict=False), g2)[1], None)
        assert a == b


def test_install():
    rp.install()
    try:
        assert pysmiles.read_smiles.__globals__["correct_aromatic_rings"] is rp.correct_aromatic_rings
        g = pysmiles.read_smiles("c1ccccc1O")
    finally:
        rp.uninstall()
    assert gstate(g) == gstate(pysmiles.read_smiles("c1ccccc1O"))
