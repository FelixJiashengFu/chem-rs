"""chem_rs.jarvis against JARVIS-Tools' pure-Python NeighborsAnalysis."""
import warnings

import numpy as np
import pytest

pytest.importorskip("jarvis")
from jarvis.analysis.structure import neighbors as nb  # noqa: E402
from jarvis.core.atoms import Atoms  # noqa: E402

from chem_rs import jarvis as rj  # noqa: E402

warnings.filterwarnings("ignore")
Up = nb.NeighborsAnalysis


def structures():
    rng = np.random.default_rng(0)
    out = []
    si = Atoms(lattice_mat=[[2.715, 2.715, 0], [0, 2.715, 2.715], [2.715, 0, 2.715]],
               coords=[[0, 0, 0], [0.25, 0.25, 0.25]], elements=["Si", "Si"])
    out.append(("Si", si))
    out.append(("NaCl", Atoms(lattice_mat=np.eye(3) * 5.64, elements=["Na"] * 4 + ["Cl"] * 4,
                              coords=[[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0],
                                      [.5, .5, .5], [.5, 0, 0], [0, .5, 0], [0, 0, .5]])))
    # a perturbed perovskite and random triclinic cells (no symmetry, mixed species)
    out.append(("CaTiO3-perturbed", Atoms(lattice_mat=np.eye(3) * 3.84 + rng.normal(0, 0.05, (3, 3)),
                                          elements=["Ca", "Ti", "O", "O", "O"],
                                          coords=np.array([[0, 0, 0], [.5, .5, .5], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]])
                                          + rng.normal(0, 0.01, (5, 3)))))
    for k in range(3):
        n = 6 + 3 * k
        L = np.diag(rng.uniform(4.5, 7, 3)) + rng.uniform(-1, 1, (3, 3))
        out.append((f"random{k}", Atoms(lattice_mat=L, coords=rng.uniform(0, 1, (n, 3)),
                                        elements=list(rng.choice(["Li", "O", "Fe", "P", "S_pv"], n)))))
    return out


S = structures()


def eq(a, b):
    if isinstance(a, dict):
        assert list(a) == list(b)
        for k in a:
            eq(a[k], b[k])
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            eq(x, y)
    elif isinstance(a, np.ndarray):
        assert a.dtype == b.dtype and a.shape == b.shape
        assert np.array_equal(a, b, equal_nan=True)
    else:
        assert type(a) is type(b) and (a == b or (a != a and b != b))


@pytest.mark.parametrize("name,atoms", S, ids=[s[0] for s in S])
def test_all_distributions(name, atoms):
    up, ours = Up(atoms), rj.NeighborsAnalysis(atoms)
    assert (up.rcut1, up.rcut2) == (ours.rcut1, ours.rcut2)
    eq(ours.get_all_distributions, up.get_all_distributions)
    for kw in [dict(), dict(rcut=4.0, c_size=8.0), dict(rcut=ours.rcut1)]:
        eq(ours.nbor_list(**kw), up.nbor_list(**kw))
    eq(ours.ang_dist_second(), up.ang_dist_second())


@pytest.mark.parametrize("max_n", [3, 7])
def test_max_n_truncation(max_n):
    atoms = S[3][1]
    up, ours = Up(atoms, max_n=max_n), rj.NeighborsAnalysis(atoms, max_n=max_n)
    eq(ours.nbor_list(), up.nbor_list())
    assert ours.nb_warn == up.nb_warn != ""
    eq(ours.get_all_distributions, up.get_all_distributions)


def test_install_cfid():
    from jarvis.ai.descriptors.cfid import CFID
    atoms = S[1][1]
    ref = CFID(atoms).get_comp_descp()
    rj.install()
    try:
        got = CFID(atoms).get_comp_descp()
    finally:
        rj.uninstall()
    eq(np.asarray(got), np.asarray(ref))
    assert nb.NeighborsAnalysis.nbor_list is rj._up["nbor_list"]


def test_fma_detected():
    assert rj.FMA in (True, False)
