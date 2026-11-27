"""chem_rs.pymatgen (diffraction hkl families) and chem_rs.matminer (RDF, PRDF) against upstream."""
import warnings

import numpy as np
import pytest

pytest.importorskip("pymatgen")
from pymatgen.core import Lattice, Structure  # noqa: E402

from chem_rs import pymatgen as rpm  # noqa: E402

warnings.filterwarnings("ignore")


def structures():
    rng = np.random.default_rng(0)
    out = [
        ("NaCl", Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [.5, .5, .5]])),
        ("Si", Structure.from_spacegroup("Fd-3m", Lattice.cubic(5.43), ["Si"], [[0, 0, 0]])),
        ("ZnO-hex", Structure.from_spacegroup("P6_3mc", Lattice.hexagonal(3.25, 5.21), ["Zn", "O"],
                                              [[1 / 3, 2 / 3, 0], [1 / 3, 2 / 3, 0.382]])),
        ("TiO2-tet", Structure.from_spacegroup("P4_2/mnm", Lattice.tetragonal(4.59, 2.96), ["Ti", "O"],
                                               [[0, 0, 0], [0.305, 0.305, 0]])),
    ]
    L = Lattice.from_parameters(5.1, 6.3, 7.2, 83, 97, 109)
    out.append(("triclinic", Structure(L, list(rng.choice(["Li", "Fe", "P", "O"], 12)), rng.uniform(0, 1, (12, 3)))))
    big = out[0][1] * (2, 2, 2)
    big.perturb(0.05, min_distance=0.0)
    out.append(("NaCl-222-perturbed", big))
    ox = out[0][1].copy()
    ox.add_oxidation_state_by_element({"Na": 1, "Cl": -1})
    out.append(("NaCl-oxi", ox))
    return out


S = structures()
IDS = [s[0] for s in S]


def same_pattern(a, b):
    assert list(a.x) == list(b.x) and list(a.y) == list(b.y) and list(a.d_hkls) == list(b.d_hkls)
    assert a.hkls == b.hkls  # list of list of {"hkl": tuple, "multiplicity": int}, order included


@pytest.mark.parametrize("name,s", S, ids=IDS)
def test_xrd_and_neutron(name, s):
    from pymatgen.analysis.diffraction.neutron import NDCalculator
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    calcs = [lambda: XRDCalculator(), lambda: XRDCalculator(wavelength="MoKa"), lambda: NDCalculator()]
    for mk in calcs:
        for kw in [dict(), dict(two_theta_range=None), dict(scaled=False)]:
            try:
                ref = mk().get_pattern(s, **kw)
            except Exception as e:  # noqa: BLE001
                ref = e
            rpm.install()
            try:
                got = mk().get_pattern(s, **kw)
            except Exception as e:  # noqa: BLE001
                got = e
            finally:
                rpm.uninstall()
            if isinstance(ref, Exception):
                assert type(got) is type(ref) and str(got) == str(ref)
            else:
                same_pattern(got, ref)


def test_unique_families_direct():
    rng = np.random.default_rng(1)
    for _ in range(50):
        n = int(rng.integers(0, 60))
        d = int(rng.choice([3, 4]))
        hkls = [tuple(int(x) for x in rng.integers(-4, 5, d)) for _ in range(n)]
        hkls += hkls[: n // 3]  # duplicates
        ref = rpm._up["get_unique_families"](hkls)
        got = rpm.get_unique_families(hkls)
        assert list(got.items()) == list(ref.items())
    # non-integer input goes to upstream
    h = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
    assert rpm.get_unique_families(h) == rpm._up["get_unique_families"](h)


mm = pytest.importorskip("matminer")
from matminer.featurizers.structure import rdf as _rdf  # noqa: E402

from chem_rs import matminer as rmm  # noqa: E402


@pytest.mark.parametrize("name,s", S, ids=IDS)
@pytest.mark.parametrize("kw", [dict(), dict(cutoff=7.5, bin_size=0.05), dict(cutoff=3.0, bin_size=0.3)])
def test_rdf(name, s, kw):
    ref = _rdf.RadialDistributionFunction(**kw).featurize(s)
    got = rmm.RadialDistributionFunction(**kw).featurize(s)
    assert got.dtype == ref.dtype and np.array_equal(got, ref)


@pytest.mark.parametrize("name,s", S, ids=IDS)
@pytest.mark.parametrize("kw", [dict(), dict(cutoff=6.0, bin_size=0.2)])
def test_prdf(name, s, kw):
    up = _rdf.PartialRadialDistributionFunction(**kw).fit([x for _, x in S])
    ours = rmm.PartialRadialDistributionFunction(**kw).fit([x for _, x in S])
    a, b = up.compute_prdf(s), ours.compute_prdf(s)
    assert np.array_equal(a[0], b[0]) and list(a[1]) == list(b[1])
    assert all(np.array_equal(a[1][k], b[1][k]) for k in a[1])
    assert np.array_equal(ours.featurize(s), up.featurize(s))
    assert ours.feature_labels() == up.feature_labels()


def test_install_roundtrip():
    rmm.install()
    try:
        s = S[0][1]
        assert np.array_equal(_rdf.RadialDistributionFunction().featurize(s), rmm.RadialDistributionFunction().featurize(s))
    finally:
        rmm.uninstall()
    assert _rdf.RadialDistributionFunction.featurize is rmm._up["featurize"]
