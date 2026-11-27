"""MS-Numpress codec in Rust, with the API of ``pynumpress``.

Byte-compatible with the reference ``MSNumpress.cpp`` (linear prediction,
positive-integer and short-logged-float compression). Decoders accept any
bytes-like object or ``uint8`` array and return ``float64`` arrays; encoders
return ``uint8`` arrays.
"""
import numpy as np

from ._core import numpress as _rs

__all__ = ["decode_linear", "decode_pic", "decode_slof", "encode_linear", "encode_pic", "encode_slof",
           "optimal_linear_fixed_point", "optimal_slof_fixed_point"]


def _bytes(data):
    if isinstance(data, np.ndarray):
        return np.ascontiguousarray(data, dtype=np.uint8).tobytes()
    return bytes(data)


def _f64(data):
    return np.ascontiguousarray(data, dtype=np.float64).ravel()


def decode_linear(data):
    return _rs.decode_linear(_bytes(data))


def decode_pic(data):
    return _rs.decode_pic(_bytes(data))


def decode_slof(data):
    return _rs.decode_slof(_bytes(data))


def encode_linear(data, fixed_point=None):
    d = _f64(data)
    return _rs.encode_linear(d, _rs.optimal_linear_fixed_point(d) if fixed_point is None else float(fixed_point))


def encode_pic(data):
    return _rs.encode_pic(_f64(data))


def encode_slof(data, fixed_point=None):
    d = _f64(data)
    return _rs.encode_slof(d, _rs.optimal_slof_fixed_point(d) if fixed_point is None else float(fixed_point))


def optimal_linear_fixed_point(data):
    return _rs.optimal_linear_fixed_point(_f64(data))


def optimal_slof_fixed_point(data):
    return _rs.optimal_slof_fixed_point(_f64(data))


# camelCase aliases used by pymzml.decoder._decode
decodeLinear, decodePic, decodeSlof = decode_linear, decode_pic, decode_slof
