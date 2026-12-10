"""MS-Numpress support for pymzML's 2.6.1 and 2.7.2 readers.

pymzML decodes MS-Numpress arrays with the optional Cython package
``pynumpress`` or a pure-Python codec. ``install()`` selects the Rust codec
and also handles Numpress dispatch for older readers. Install before opening
a file so readers that cache their decoding method use the new dispatch.
"""
from base64 import b64decode
from zlib import decompress

import numpy as np
import pymzml.decoder as _dec
import pymzml.msdata as _msdata
import pymzml.spec as _spec

from . import numpress

__all__ = ["install", "uninstall"]

_up = {"spec": _spec.MSDecoder, "decoder": _dec.MSDecoder}
_legacy_decode = _msdata.MsData._decode_to_numpy if not hasattr(_msdata, "_NUMPRESS_COMPRESSIONS") else None

_LEGACY_NAMES = {}
for _method, _name, _decode in (
    ("linear", "linear prediction", numpress.decode_linear),
    ("pic", "positive integer", numpress.decode_pic),
    ("slof", "short logged float", numpress.decode_slof),
):
    _LEGACY_NAMES[f"ms-np-{_method}"] = (_decode, False)
    _term = f"MS-Numpress {_name} compression"
    _LEGACY_NAMES[_term] = (_decode, False)
    _LEGACY_NAMES[f"{_term} followed by zlib compression"] = (_decode, True)


def _decode_legacy(self, data, d_array_length, data_type, comp):
    for name in comp:
        if name in _LEGACY_NAMES:
            decoder, zlib_after = _LEGACY_NAMES[name]
            raw = b64decode(data)
            if not raw:
                return np.empty(0, dtype=np.float64)
            if zlib_after or "zlib" in comp or "zlib compression" in comp:
                raw = decompress(raw)
            return decoder(raw)
    return _legacy_decode(self, data, d_array_length, data_type, comp)


def install():
    _spec.MSDecoder = numpress
    _dec.MSDecoder = numpress
    if _legacy_decode is not None:
        _msdata.MsData._decode_to_numpy = _decode_legacy


def uninstall():
    _spec.MSDecoder = _up["spec"]
    _dec.MSDecoder = _up["decoder"]
    if _legacy_decode is not None:
        _msdata.MsData._decode_to_numpy = _legacy_decode
