"""spectra-rs: Rust acceleration for spectroscopy and mass spectrometry: matchms, nmrsim, Pyteomics, chemotools, impedance.py, MS-Numpress/pymzML.

Every submodule is ``chem_rs.<name>`` itself; see the chem-rs README for coverage and exactness.
"""
import importlib

from chem_rs._patches import PatchGroup as _PatchGroup

__version__ = "0.1.0"
MODULES = ('matchms', 'nmrsim', 'pyteomics', 'chemotools', 'impedance', 'numpress', 'pymzml')
__all__ = ["MODULES", "install_all", "uninstall_all", *MODULES]


def __getattr__(name):
    if name in MODULES:
        return importlib.import_module(f"{__name__}.{name}")
    raise AttributeError(name)


# Matchms and Numpress expose direct APIs.
_patches = _PatchGroup((
    "nmrsim", "pyteomics", "chemotools", "impedance", "pymzml",
))


def install_all():
    """Patch available upstream libraries and return the active names."""
    return _patches.install()


def uninstall_all():
    """Undo upstream patches applied by install_all()."""
    _patches.uninstall()
