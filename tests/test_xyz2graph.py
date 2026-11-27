"""chem_rs.xyz2graph against xyz2graph's dense distance-matrix bond search.

xyz2graph pins an older networkx, so this file is run in its own environment."""
import numpy as np
import pytest

x2g = pytest.importorskip("xyz2graph")
from xyz2graph import MolGraph  # noqa: E402
from xyz2graph import graph as _g  # noqa: E402

from chem_rs import xyz2graph as rx  # noqa: E402

ELEMS = ["C", "H", "N", "O", "S", "Cl", "Fe", "Pd", "Br", "I", "Na"]


def write(path, el, X, fmt="{:.6f}"):
    path.write_text(f"{len(el)}\nc\n" + "".join(f"{e} {fmt.format(a)} {fmt.format(b)} {fmt.format(c)}\n"
                                               for e, (a, b, c) in zip(el, X)))


def snapshot(m):
    return [(b.atom1.index, b.atom2.index, b.length) for b in m.bonds]


def both(path):
    up = MolGraph()
    up.read_xyz(path)
    rx.install()
    try:
        ours = MolGraph()
        ours.read_xyz(path)
    finally:
        rx.uninstall()
    return up, ours


def cases():
    rng = np.random.default_rng(0)
    out = []
    for k, n in enumerate([1, 2, 3, 10, 63, 64, 65, 300, 1500]):
        dens = [0.05, 0.15, 0.4][k % 3]
        L = (n / dens) ** (1 / 3)
        out.append((f"random{n}", list(rng.choice(ELEMS, n)), rng.uniform(-L / 2, L / 2, (n, 3)), "{:.6f}"))
    # lattice where many pairs sit exactly on (and next to) the threshold
    g = np.arange(9) * 0.99
    X = np.array(np.meshgrid(g, g, g)).reshape(3, -1).T
    out.append(("lattice", ["C"] * len(X), X, "{:.2f}"))
    out.append(("lattice-jitter", ["C"] * len(X), X + rng.normal(0, 1e-9, X.shape), "{:.12f}"))
    # duplicates (d = 0 and d = 0.1 must not bond) and a far-flung outlier
    X = rng.uniform(0, 5, (120, 3))
    X[1] = X[0]
    X[3] = X[2] + [0.1, 0, 0]
    X[-1] = [1e7, 0, 0]
    out.append(("dup-outlier", list(rng.choice(ELEMS, 120)), X, "{:.6f}"))
    return out


@pytest.mark.parametrize("name,el,X,fmt", cases(), ids=[c[0] for c in cases()])
def test_read_xyz(tmp_path, name, el, X, fmt):
    p = tmp_path / "m.xyz"
    write(p, el, X, fmt)
    up, ours = both(p)
    assert snapshot(ours) == snapshot(up)
    assert all(b.atom1 is ours.atoms[b.atom1.index] and b.atom2 is ours.atoms[b.atom2.index] for b in ours.bonds)


def test_radii_and_remove(tmp_path):
    rng = np.random.default_rng(3)
    p = tmp_path / "m.xyz"
    write(p, list(rng.choice(ELEMS, 400)), rng.uniform(0, 12, (400, 3)))
    ref = MolGraph()
    ref.read_xyz(p)
    rx.install()
    try:
        m = MolGraph()
        m.read_xyz(p)
        m.set_element_radius("C", 1.4)
        ref.set_element_radius("C", 1.4)
        assert snapshot(m) == snapshot(ref)
        a = m.remove(elements=["H"])
    finally:
        rx.uninstall()
    b = ref.remove(elements=["H"])
    assert snapshot(a) == snapshot(b)


def test_bonds_function():
    rng = np.random.default_rng(5)
    X = rng.uniform(0, 10, (700, 3))
    r = rng.uniform(0.3, 1.6, 700)
    d = np.sqrt(np.einsum("ijk,ijk->ij", X[:, None] - X, X[:, None] - X))
    i, j = np.nonzero(np.logical_and(0.1 < d, (r[:, None] + r) * 1.3 > d))
    k = i < j
    a, b = rx.bonds(X, r)
    assert a.tolist() == i[k].tolist() and b.tolist() == j[k].tolist()
    X[4] = np.nan
    a2, b2 = rx.bonds(X, r)  # non-finite input takes the dense path
    assert 4 not in set(a2.tolist()) | set(b2.tolist())


def test_install_roundtrip():
    rx.install()
    assert _g.MolGraph._generate_bonds is rx._generate_bonds
    rx.uninstall()
    assert _g.MolGraph._generate_bonds is rx._up["_generate_bonds"]
