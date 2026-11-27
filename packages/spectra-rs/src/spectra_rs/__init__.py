"""spectra-rs: Rust acceleration for spectroscopy and mass spectrometry: matchms, nmrsim, Pyteomics, chemotools, impedance.py, MS-Numpress/pymzML.

Every submodule is ``chem_rs.<name>`` itself; see the chem-rs README for coverage and exactness.
"""
import importlib

__version__ = "0.1.0"
MODULES = ('matchms', 'nmrsim', 'pyteomics', 'chemotools', 'impedance', 'numpress', 'pymzml')
__all__ = ["MODULES", "install_all", "uninstall_all", *MODULES]


def __getattr__(name):
    if name in MODULES:
        return importlib.import_module(f"{__name__}.{name}")
    raise AttributeError(name)


def install_all():
    """Call ``install()`` on every module whose upstream library is importable; returns the names patched."""
    done = []
    for name in MODULES:
        try:
            m = importlib.import_module(f"chem_rs.{name}")
        except ImportError:
            continue
        if hasattr(m, "install"):
            m.install()
            done.append(name)
    return done


def uninstall_all():
    for name in MODULES:
        try:
            m = importlib.import_module(f"chem_rs.{name}")
        except ImportError:
            continue
        if hasattr(m, "uninstall"):
            m.uninstall()
