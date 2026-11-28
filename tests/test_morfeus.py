"""chem_rs.morfeus against MORFEUS: identical classified points and results."""
import warnings

import numpy as np
import pytest

Chem = pytest.importorskip("rdkit.Chem")  # before morfeus: openbabel loaded first crashes RDKit
mf = pytest.importorskip("morfeus")
Chem = pytest.importorskip("rdkit.Chem")
from rdkit.Chem import AllChem  # noqa: E402

from chem_rs import morfeus as rm  # noqa: E402

SMILES = ["P(c1ccccc1)(c1ccccc1)c1ccccc1", "P(C)(C)C", "P(C(C)(C)C)(C(C)(C)C)C(C)(C)C", "P(C1CCCCC1)(C1CCCCC1)C1CCCCC1",
          "P(OC)(OC)OC", "N1C=CN(C1=[*])c1c(C)cc(C)cc1C", "c1ccncc1", "CC(=O)Nc1ccc(O)cc1", "OCC(O)CO",
          "CC(C)Cc1ccc(cc1)C(C)C(=O)O", "C1CC2CCC1C2", "FC(F)(F)c1cc(cc(c1)C(F)(F)F)P(c1ccccc1)c1ccccc1", "O", "[He]"]


def complexes():
    out = []
    for k, s in enumerate(SMILES):
        m = Chem.MolFromSmiles(s.replace("=[*]", ""))
        m = Chem.AddHs(m)
        if AllChem.EmbedMolecule(m, randomSeed=k + 1) != 0:
            continue
        el = [a.GetSymbol() for a in m.GetAtoms()]
        X = m.GetConformer().GetPositions()
        if len(el) > 1:
            d = X[0] - X[1:].mean(0)
            d = d / (np.linalg.norm(d) or 1.0)
        else:
            d = np.array([0.0, 0.0, 1.0])
        out.append((["Pd"] + el, np.vstack([X[0] + 2.28 * d, X])))
    return out


CPX = complexes()


@pytest.mark.parametrize("i", range(len(CPX)))
@pytest.mark.parametrize("kw", [dict(), dict(probe_radius=0.0), dict(density=0.05, radii_type="bondi")])
def test_sasa(i, kw):
    el, X = CPX[i]
    a, b = rm.SASA(el, X, **kw), mf.SASA(el, X, **kw)
    assert a.area == b.area and a.volume == b.volume and a.atom_areas == b.atom_areas
    assert [x.volume for x in a._atoms] == [x.volume for x in b._atoms]
    for x, y in zip(a._atoms, b._atoms):
        assert np.array_equal(x.occluded_mask, y.occluded_mask) and np.array_equal(x.point_areas, y.point_areas)
        assert np.array_equal(x.points, y.points) and np.array_equal(x.point_volumes, y.point_volumes)


@pytest.mark.parametrize("i", range(len(CPX)))
@pytest.mark.parametrize("kw", [dict(), dict(include_hs=True), dict(radius=5.0, density=0.002),
                                dict(excluded_atoms=[2], radii_scale=1.0), dict(z_axis_atoms=[2])])
def test_buried_volume(i, kw):
    el, X = CPX[i]
    if len(el) < 3 and ("excluded_atoms" in kw or "z_axis_atoms" in kw):
        pytest.skip("too few atoms")
    a, b = rm.BuriedVolume(el, X, 1, **kw), mf.BuriedVolume(el, X, 1, **kw)
    assert a.fraction_buried_volume == b.fraction_buried_volume
    assert a.buried_volume == b.buried_volume and a.free_volume == b.free_volume
    assert np.array_equal(a._buried_points, b._buried_points) and np.array_equal(a._sphere.points, b._sphere.points)
    assert all(getattr(a._sphere, k) == getattr(b._sphere, k) for k in ("radius", "area", "volume", "circumference", "density"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a.octant_analysis()
        b.octant_analysis()
    assert a.octants == b.octants and a.quadrants == b.quadrants


def test_install():
    rm.install()
    try:
        assert mf.SASA is rm.SASA and mf.BuriedVolume is rm.BuriedVolume
    finally:
        rm.uninstall()
    assert mf.SASA is rm._up["SASA"]
