"""cryst-rs / spectra-rs / qc-rs: themed front doors to chem_rs."""
import importlib
import os
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..", "packages")
for d in ("cryst-rs", "spectra-rs", "qc-rs"):
    sys.path.insert(0, os.path.join(ROOT, d, "src"))


@pytest.mark.parametrize("pkg", ["cryst_rs", "spectra_rs", "qc_rs"])
def test_aliases_are_chem_rs_modules(pkg):
    p = importlib.import_module(pkg)
    for name in p.MODULES:
        try:
            ours = importlib.import_module(f"chem_rs.{name}")
        except ImportError:
            continue
        assert importlib.import_module(f"{pkg}.{name}") is ours
        assert getattr(p, name) is ours


@pytest.mark.parametrize("pkg", ["cryst_rs", "spectra_rs", "qc_rs"])
def test_install_all_roundtrip(pkg):
    p = importlib.import_module(pkg)
    done = p.install_all()
    try:
        assert set(done) <= set(p.MODULES)
    finally:
        p.uninstall_all()
