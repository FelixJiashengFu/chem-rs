"""chem-rs: Rust (PyO3) acceleration for the Python chemistry stack.

Each submodule mirrors one upstream library's public API. Import the
submodule you need, e.g. ``from chem_rs import selfies as sf``.
"""
from ._core import __version__

__all__ = ["__version__"]
