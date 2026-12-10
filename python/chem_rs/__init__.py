"""chem-rs: Rust (PyO3) acceleration for the Python chemistry stack.

Submodules implement selected APIs and faster paths for upstream libraries.
Import the one you need, e.g. ``from chem_rs import selfies as sf``. Some
shims offer opt-in process-wide patches via ``install()`` and ``uninstall()``.
"""
from ._core import __version__

__all__ = ["__version__"]
