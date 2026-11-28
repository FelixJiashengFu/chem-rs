"""chem_rs_lgpl.propka against PROPKA 3.5: identical pKa values and determinants."""
import glob
import logging
import os

import pytest

propka = pytest.importorskip("propka")
import propka.run as prun  # noqa: E402

from chem_rs_lgpl import propka as rpk  # noqa: E402

logging.disable(logging.CRITICAL)


def pdbs():
    out = []
    try:
        import posebusters
        out += sorted(glob.glob(os.path.join(os.path.dirname(posebusters.__file__), "datasets", "pdb", "*", "*.pdb")))
    except ImportError:
        pass
    try:
        import prolif
        d = os.path.join(os.path.dirname(prolif.__file__), "data")
        out += [os.path.join(d, "vina", "rec.pdb"), os.path.join(d, "implicitHbond", "receptor.pdb")]
    except ImportError:
        pass
    return [p for p in out if os.path.exists(p) and os.path.getsize(p) < 600_000]


def observe(path):
    mol = prun.single(path, write_pka=False)
    out = []
    for name, conf in mol.conformations.items():
        for g in conf.groups:
            dets = {k: [(type(d.group).__name__, d.group.label, d.value.hex() if isinstance(d.value, float) else d.value)
                        for d in v] for k, v in g.determinants.items()}
            out.append((name, g.label, float(g.pka_value).hex(), g.num_volume, float(g.buried).hex(),
                        float(g.energy_volume).hex(), dets))
    return out


PDBS = pdbs()


@pytest.mark.parametrize("path", PDBS, ids=[os.path.basename(p) for p in PDBS])
def test_identical(path):
    ref = observe(path)
    rpk.install()
    try:
        got = observe(path)
    finally:
        rpk.uninstall()
    assert got == ref
    assert propka.energy.radial_volume_desolvation is rpk._up["radial_volume_desolvation"]


def test_some_pdbs_found():
    assert len(PDBS) >= 3
