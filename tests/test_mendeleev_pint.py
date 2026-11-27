"""chem_rs.mendeleev and chem_rs.pint against upstream."""
import random

import numpy as np
import pytest

mendeleev = pytest.importorskip("mendeleev")
pint = pytest.importorskip("pint")

from chem_rs import mendeleev as cm  # noqa: E402
from chem_rs import pint as cp  # noqa: E402

COLS = ["atomic_number", "symbol", "name", "atomic_weight", "en_pauling", "density", "covalent_radius_pyykko",
        "electron_affinity", "block", "period", "group_id", "econf"]


@pytest.mark.parametrize("ids", ["Fe", 26, "Iron", "H", 118, "Og", ["C", "Hydrogen", 8]])
def test_element_same(ids):
    a, b = cm.element(ids), mendeleev.element(ids)
    a, b = (a, b) if isinstance(a, list) else ([a], [b])
    for x, y in zip(a, b):
        assert [repr(getattr(x, c)) for c in COLS] == [repr(getattr(y, c)) for c in COLS]
        assert [repr((i.mass_number, i.mass, i.abundance)) for i in x.isotopes] == \
               [repr((i.mass_number, i.mass, i.abundance)) for i in y.isotopes]
        assert x.ionenergies == y.ionenergies
    assert cm.element(ids) is cm.element(ids) or isinstance(ids, list)


@pytest.mark.parametrize("bad", ["Xx", 0, 1.5, None])
def test_element_errors(bad):
    def out(f):
        try:
            f(bad)
        except Exception as e:
            return type(e).__name__, str(e)
    assert out(cm.element) == out(mendeleev.element)


def test_install():
    cm.install()
    try:
        assert mendeleev.element("Cu") is mendeleev.element("Cu")
    finally:
        cm.uninstall()


def test_properties():
    df = cm.properties(["Fe", 8, "Carbon"], ["atomic_weight", "symbol"])
    assert list(df["symbol"]) == ["Fe", "O", "C"]
    assert list(df["atomic_weight"]) == [mendeleev.element(x).atomic_weight for x in ["Fe", "O", "C"]]


PAIRS = [("kJ/mol", "kcal/mol"), ("hartree", "eV"), ("angstrom", "bohr"), ("atm", "Pa"), ("bar", "mmHg"),
         ("degC", "K"), ("degF", "degC"), ("K", "degC"), ("L*atm", "J"), ("g/cm**3", "kg/m**3")]


@pytest.mark.parametrize("src,dst", PAIRS)
def test_converter(src, dst):
    u = pint.get_application_registry()
    f = cp.converter(src, dst)
    rnd = random.Random(1)
    for _ in range(200):
        x = rnd.uniform(-1e3, 1e3)
        assert f(x) == u.Quantity(x, src).to(dst).magnitude
    xs = np.linspace(-5, 5, 101)
    assert np.array_equal(f(xs), u.Quantity(xs, src).to(dst).magnitude)


def test_converter_dimension_error():
    with pytest.raises(pint.DimensionalityError):
        cp.converter("m", "s")
