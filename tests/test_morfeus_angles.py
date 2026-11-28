"""chem_rs.morfeus.ConeAngle against MORFEUS's internal cone search: identical results."""
import math
import warnings

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem")  # before morfeus: openbabel loaded first crashes RDKit
mf = pytest.importorskip("morfeus")
from rdkit import RDLogger  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

import morfeus.cone_angle as ca  # noqa: E402

from chem_rs import morfeus as rm  # noqa: E402
from chem_rs import _core  # noqa: E402

from conftest import rdkit_corpus  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def ligand(smiles, seed, bond=2.28):
    m = Chem.MolFromSmiles(smiles)
    if m is None or m.GetNumAtoms() > 45:
        return None
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
        return None
    el = [a.GetSymbol() for a in m.GetAtoms()]
    X = m.GetConformer().GetPositions()
    if len(el) > 1:
        d = X[0] - X[1:].mean(0)
        d = d / (np.linalg.norm(d) or 1.0)
    else:
        d = np.array([0.0, 0.0, 1.0])
    # a slight tilt so the metal is not exactly on the ligand's centroid axis
    rot = np.array([0.3, -0.2, 0.1]) * (seed % 3)
    d = d + rot
    d /= np.linalg.norm(d)
    return ["Pd"] + el, np.vstack([X[0] + bond * d, X])


PHOSPHINES = ["P(c1ccccc1)(c1ccccc1)c1ccccc1", "P(C)(C)C", "P(C(C)(C)C)(C(C)(C)C)C(C)(C)C", "P(OC)(OC)OC",
              "P(c1ccccc1C)(c1ccccc1C)c1ccccc1C", "P(C1CCCC1)(C1CCCC1)C1CCCC1", "P(CC)(CC)CC", "P(F)(F)F",
              "P(c1ccc(C)cc1)(c1ccc(C)cc1)c1ccc(C)cc1", "P(C(C)C)(C(C)C)C(C)C", "P(N(C)C)(N(C)C)N(C)C",
              "FC(F)(F)c1cc(cc(c1)C(F)(F)F)P(c1ccccc1)c1ccccc1", "P(c1ccccc1)(c1ccccc1)C", "N1C=CN(C1)c1c(C)cc(C)cc1C",
              "c1ccncc1", "O", "[He]", "C#O", "N#CC", "OCC(O)CO"]
CASES = []
for k, s in enumerate(PHOSPHINES):
    for seed in (1, 2, 3):
        L = ligand(s, seed + 10 * k)
        if L:
            CASES.append(L)
for k, s in enumerate(rdkit_corpus(n_random=0)[:160]):
    L = ligand(s, k + 1)
    if L:
        CASES.append(L)


def observe(cls, el, X, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            c = cls(el, X, 1, **kw)
        except Exception as e:  # noqa: BLE001
            return ("error", type(e), str(e), [str(x.message) for x in w])
    return ("ok", c.cone_angle.hex(), tuple(c.tangent_atoms), c._cone.angle.hex(), c._cone.normal.tobytes(),
            [a.index for a in c._cone.atoms], [a.index for a in getattr(c, "_loop_atoms", [])],
            getattr(c, "_max_2_cone", None) and c._max_2_cone.normal.tobytes(), [str(x.message) for x in w])


@pytest.mark.parametrize("chunk", range(8))
def test_internal_identical(chunk):
    for el, X in CASES[chunk::8]:
        assert observe(rm.ConeAngle, el, X, method="internal") == observe(ca.ConeAngle, el, X, method="internal")


def test_default_method_falls_back_identically():
    try:
        import libconeangle  # noqa: F401
        pytest.skip("libconeangle installed: MORFEUS's default does not use the internal search")
    except ImportError:
        pass
    for el, X in CASES[:30]:
        assert observe(rm.ConeAngle, el, X) == observe(ca.ConeAngle, el, X)


def test_rust_path_taken():
    """Most searches are decided in Rust, including the three-atom ones."""
    calls = []
    orig = _core.morfeus.cone_search

    def spy(*a):
        r = orig(*a)
        calls.append(r)
        return r

    rm._rs.cone_search = spy
    try:
        for el, X in CASES[:60]:
            observe(rm.ConeAngle, el, X, method="internal")
    finally:
        rm._rs.cone_search = orig
    done = [r for r in calls if not r[0] and not r[6]]
    assert len(done) >= 0.8 * 60
    assert any(r[1] == 3 for r in done) and any(r[1] == 2 for r in done)


def symmetric(n_sub, r=1.8, tilt=1.2, elem="H"):
    """Exactly symmetric fans: ties everywhere, so the safe path must take over."""
    X = [[0.0, 0.0, 0.0], [0.0, 0.0, -2.3]]
    for i in range(n_sub):
        a = 2 * math.pi * i / n_sub
        X.append([r * math.cos(a), r * math.sin(a), -2.3 - tilt])
    return ["Pd", "P"] + [elem] * n_sub, np.array(X)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 6])
@pytest.mark.parametrize("elem", ["H", "Cl"])
def test_degenerate_geometries(n, elem):
    el, X = symmetric(n, elem=elem)
    assert observe(rm.ConeAngle, el, X, method="internal") == observe(ca.ConeAngle, el, X, method="internal")


def test_errors_and_radii():
    el, X = CASES[0]
    Y = X.copy()
    Y[2] = Y[0] + [0.5, 0, 0]  # inside the metal's vdW radius
    assert observe(rm.ConeAngle, el, Y, method="internal") == observe(ca.ConeAngle, el, Y, method="internal")
    for kw in (dict(radii_type="bondi"), dict(radii=np.full(len(el), 1.5)), dict(method="nope")):
        assert observe(rm.ConeAngle, el, X, **kw) == observe(ca.ConeAngle, el, X, **kw)


def test_install():
    rm.install()
    try:
        assert mf.ConeAngle is rm.ConeAngle and ca.ConeAngle is rm.ConeAngle
    finally:
        rm.uninstall()
    assert mf.ConeAngle is not rm.ConeAngle


def observe_solid(cls, el, X, **kw):
    try:
        s = cls(el, X, 1, **kw)
    except Exception as e:  # noqa: BLE001
        return ("error", type(e), str(e))
    return ("ok", repr(s.solid_angle), type(s.solid_angle), repr(s.cone_angle), type(s.cone_angle), repr(s.G),
            s._mask.dtype, s._mask.tobytes(), [a.index for a in s._atoms], s._sphere.points.tobytes())


@pytest.mark.parametrize("chunk", range(4))
def test_solid_angle_identical(chunk):
    for el, X in CASES[chunk::4]:
        assert observe_solid(rm.SolidAngle, el, X) == observe_solid(mf.SolidAngle, el, X)


@pytest.mark.parametrize("kw", [dict(density=0.01), dict(density=0.0005), dict(radii_type="bondi"), dict(radii_type="alvarez")])
def test_solid_angle_options(kw):
    for el, X in CASES[:12]:
        assert observe_solid(rm.SolidAngle, el, X, **kw) == observe_solid(mf.SolidAngle, el, X, **kw)


def test_solid_angle_edges():
    el, X = CASES[0]
    Y = X.copy()
    Y[2] = Y[0] + [0.5, 0, 0]  # inside the metal: asin domain error in MORFEUS too
    assert observe_solid(rm.SolidAngle, el, Y) == observe_solid(mf.SolidAngle, el, Y)
    assert observe_solid(rm.SolidAngle, el, X, radii=np.full(len(el), 1.2)) == \
        observe_solid(mf.SolidAngle, el, X, radii=np.full(len(el), 1.2))
    for args in ((el, X, 0), (["Pd"], X[:1], 1)):
        a = b = None
        try:
            rm.SolidAngle(*args)
        except Exception as e:  # noqa: BLE001
            a = (type(e), str(e))
        try:
            mf.SolidAngle(*args)
        except Exception as e:  # noqa: BLE001
            b = (type(e), str(e))
        assert a == b
    rm.install()
    try:
        assert mf.SolidAngle is rm.SolidAngle
    finally:
        rm.uninstall()
    assert mf.SolidAngle is not rm.SolidAngle
