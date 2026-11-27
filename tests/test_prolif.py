"""chem_rs.prolif against ProLIF's pairwise VdWContact."""
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")
plf = pytest.importorskip("prolif")
mda = pytest.importorskip("MDAnalysis")
from rdkit.Geometry import Point3D  # noqa: E402

from chem_rs import prolif as rpl  # noqa: E402


def test_distance_formula_matches_rdkit():
    rng = np.random.default_rng(0)
    A, B = rng.uniform(-50, 50, (20000, 3)), rng.uniform(-50, 50, (20000, 3))
    d = A - B
    ours = np.sqrt((d[:, 0] * d[:, 0] + d[:, 1] * d[:, 1]) + d[:, 2] * d[:, 2])
    ref = np.array([Point3D(*a).Distance(Point3D(*b)) for a, b in zip(A, B)])
    assert np.array_equal(ours, ref)


def run(fp_kwargs, frames, select):
    u = mda.Universe(plf.datafiles.TOP, plf.datafiles.TRAJ)
    lig = u.select_atoms("resname LIG")
    prot = u.select_atoms(select, ligand=lig)
    fp = plf.Fingerprint(**fp_kwargs)
    fp.run(u.trajectory[frames], lig, prot, n_jobs=1, progress=False)
    return fp.ifp


@pytest.mark.parametrize("fp_kwargs", [dict(), dict(interactions=["VdWContact"], parameters={"VdWContact": {"tolerance": 0.3}}),
                                       dict(interactions=["VdWContact"], parameters={"VdWContact": {"preset": "csd"}}),
                                       dict(count=True)])
def test_fingerprint_identical(fp_kwargs):
    sel = "protein and byres around 6.0 group ligand"
    ref = run(fp_kwargs, slice(0, 12, 3), sel)
    rpl.install()
    try:
        got = run(fp_kwargs, slice(0, 12, 3), sel)
    finally:
        rpl.uninstall()
    assert got == ref
    assert repr(got) == repr(ref)


def test_missing_radius_falls_back():
    v = plf.interactions.VdWContact(preset="mdanalysis")
    v.vdwradii = {k: r for k, r in v.vdwradii.items() if k != "C"}
    u = mda.Universe(plf.datafiles.TOP, plf.datafiles.TRAJ)
    lig = plf.Molecule.from_mda(u.select_atoms("resname LIG"))
    prot = plf.Molecule.from_mda(u.select_atoms("protein and byres around 4.0 group ligand", ligand=u.select_atoms("resname LIG")))
    res = prot[0]
    with pytest.raises(ValueError) as e1:
        list(rpl._up["detect"](v, lig, res))
    v._vdw_cache.clear()
    with pytest.raises(ValueError) as e2:
        list(rpl.detect(v, lig, res))
    assert str(e1.value) == str(e2.value)
