"""chem_rs_lgpl.ase.EMT against ase.calculators.emt.EMT."""
import numpy as np
import pytest

ase = pytest.importorskip("ase")
from ase import Atoms  # noqa: E402
from ase.build import bulk, fcc111, molecule  # noqa: E402
from ase.calculators import emt as aemt  # noqa: E402
from ase.calculators.calculator import PropertyNotImplementedError  # noqa: E402

from chem_rs_lgpl import ase as remt  # noqa: E402

Up, Rs = aemt.EMT, remt.EMT


def props(calc_cls, atoms, **kw):
    a = atoms.copy()
    a.calc = calc_cls(**kw)
    out = {"energy": a.get_potential_energy(), "energies": a.get_potential_energies(), "forces": a.get_forces()}
    try:
        out["stress"] = a.get_stress()
    except PropertyNotImplementedError as e:
        out["stress"] = ("PropertyNotImplementedError", str(e))
    out["types"] = (type(out["energy"]), out["forces"].dtype, out["forces"].shape)
    return out


def same(a, b):
    assert a["types"] == b["types"]
    scale = max(1.0, abs(a["energy"]))
    assert abs(a["energy"] - b["energy"]) <= 1e-12 * scale
    np.testing.assert_allclose(a["energies"], b["energies"], rtol=0, atol=1e-12 * scale)
    np.testing.assert_allclose(a["forces"], b["forces"], rtol=0, atol=1e-11)
    if isinstance(a["stress"], tuple):
        assert a["stress"] == b["stress"]
    else:
        np.testing.assert_allclose(a["stress"], b["stress"], rtol=0, atol=1e-12)


def systems():
    rng = np.random.default_rng(3)
    out = []
    for el in ["Al", "Cu", "Ag", "Au", "Ni", "Pd", "Pt"]:
        a = bulk(el, "fcc", cubic=True).repeat((3, 3, 3))
        a.rattle(0.05, seed=1)
        out.append((f"{el} bulk", a))
    a = bulk("Cu", "fcc", a=3.6, cubic=True).repeat((4, 4, 4))
    a.rattle(0.1, seed=2)
    a.numbers[rng.random(len(a)) < 0.4] = 79
    a.numbers[rng.random(len(a)) < 0.1] = 46
    out.append(("CuAuPd alloy", a))
    out.append(("Cu primitive (many images)", bulk("Cu", "fcc", a=3.6)))
    tri = bulk("Ni", "fcc", a=3.52).repeat((2, 3, 2))
    tri.set_cell(tri.cell[:] + [[0, 0.3, 0.1], [0.2, 0, -0.1], [0.4, 0.2, 0]], scale_atoms=True)
    tri.rattle(0.05, seed=4)
    out.append(("Ni triclinic", tri))
    out.append(("Pt(111) slab, pbc=(1,1,0)", fcc111("Pt", (3, 3, 4), vacuum=6.0)))
    cl = bulk("Au", "fcc", cubic=True).repeat((3, 3, 3))
    cl.pbc = False
    cl.cell = [0, 0, 0]
    out.append(("Au cluster, no cell", cl))
    m = molecule("CH3CH2OH")
    m.rattle(0.02, seed=5)
    out.append(("ethanol (H, C, O parameters)", m))
    nm = Atoms("N2O", positions=[[0, 0, 0], [1.1, 0, 0], [2.3, 0.2, 0]])
    out.append(("N2O", nm))
    out.append(("isolated atom", Atoms("Cu", positions=[[0, 0, 0]], cell=[20, 20, 20], pbc=True)))
    out.append(("dimer far apart", Atoms("Cu2", positions=[[0, 0, 0], [15, 0, 0]])))
    w = bulk("Al", "fcc", cubic=True).repeat((3, 3, 3))
    w.positions += [[7.0, -5.0, 13.0]]  # outside the cell: unwrapped positions
    w.rattle(0.03, seed=6)
    out.append(("Al shifted outside cell", w))
    return out


SYS = systems()


@pytest.mark.parametrize("name,atoms", SYS, ids=[s[0] for s in SYS])
@pytest.mark.parametrize("kw", [{}, {"asap_cutoff": True}])
def test_properties(name, atoms, kw):
    same(props(Rs, atoms, **kw), props(Up, atoms, **kw))


def test_md_steps_and_number_changes():
    a = bulk("Cu", "fcc", a=3.6, cubic=True).repeat((3, 3, 3))
    b = a.copy()
    a.calc, b.calc = Up(), Rs()
    rng = np.random.default_rng(9)
    for step in range(6):
        d = rng.normal(0, 0.02, a.positions.shape)
        a.positions += d
        b.positions += d
        if step == 3:
            a.numbers[:5] = b.numbers[:5] = 79
        for x, y in ((a.get_potential_energy(), b.get_potential_energy()),):
            assert abs(x - y) < 1e-11
        np.testing.assert_allclose(a.get_forces(), b.get_forces(), atol=1e-11, rtol=0)


def test_sparse_nonperiodic_geometry_uses_small_grid():
    atoms = Atoms("Cu3", positions=[[0, 0, 0], [2.5, 0, 0], [1e6, 1e6, 1e6]])
    same(props(Rs, atoms), props(Up, atoms))


def test_calculate_accepts_none_for_properties():
    atoms = bulk("Cu")
    calc = Rs()
    calc.calculate(atoms, properties=None)
    assert "energy" in calc.results


def test_unsupported_element_and_install():
    bad = Atoms("Fe2", positions=[[0, 0, 0], [2.4, 0, 0]])
    msgs = []
    for cls in (Up, Rs):
        b = bad.copy()
        b.calc = cls()
        with pytest.raises(NotImplementedError) as e:
            b.get_potential_energy()
        msgs.append(str(e.value))
    assert msgs[0] == msgs[1]
    remt.install()
    try:
        assert aemt.EMT is Rs
        import ase.calculators.emt as m
        assert m.EMT is Rs
    finally:
        remt.uninstall()
    assert aemt.EMT is Up
