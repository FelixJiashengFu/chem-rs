"""MS-Numpress support for ``pymzml`` (tested with pymzML 2.7).

pymzML decodes MS-Numpress arrays with the optional Cython package
``pynumpress``; without it, it falls back to a pure-Python class whose
methods take no arguments, so numpress-compressed files fail to read.
``install()`` makes pymzML use the Rust codec in ``chem_rs.numpress``
(same interface as pynumpress), which fixes that and is fast.

Everything else in pymzML (XML parsing, base64/zlib) is already C code.
"""
import pymzml.decoder as _dec
import pymzml.spec as _spec

from . import numpress

__all__ = ["install", "uninstall"]

_up = {"spec": _spec.MSDecoder, "decoder": _dec.MSDecoder}


def install():
    _spec.MSDecoder = numpress
    _dec.MSDecoder = numpress


def uninstall():
    _spec.MSDecoder = _up["spec"]
    _dec.MSDecoder = _up["decoder"]
