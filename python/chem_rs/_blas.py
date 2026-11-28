"""How NumPy's BLAS evaluates 3-vector dot products on this machine.

OpenBLAS kernels may fuse multiply-adds (``fma(x2, y2, fma(x1, y1, fma(x0, y0, +0.0)))``).
``FMA`` is True for the fused form, False for the plain left-to-right sum and None when
neither reproduces ``np.dot``/``np.linalg.norm`` (callers then use their upstream code).
"""
import math

import numpy as np


def _detect_fma():
    rng = np.random.default_rng(12345)
    X, Y = rng.uniform(-9, 9, (64, 3)), rng.uniform(-9, 9, (64, 3))
    L = rng.uniform(-9, 9, (3, 3))

    fused = _fma3

    def plain(a, b):
        return ((0.0 + a[0] * b[0]) + a[1] * b[1]) + a[2] * b[2]

    def check(f):
        return all(np.dot(list(x), list(y)) == f(x, y) and np.linalg.norm(x) == np.sqrt(f(x, x)) and
                   all(np.dot(x, L)[c] == f(x, L[:, c]) for c in range(3)) for x, y in zip(X, Y))
    z = np.array([-0.0, -0.0, -0.0])
    if math.copysign(1.0, np.dot(list(z), [1.0, 1.0, 1.0])) < 0 or math.copysign(1.0, np.dot(z, np.eye(3))[0]) < 0:
        return None  # accumulator does not start at +0.0
    if check(plain):
        return False
    if check(fused):
        return True
    return None


def _fma3(a, b):
    from fractions import Fraction as F
    acc = float(F(a[0]) * F(b[0])) + 0.0
    acc = float(F(a[1]) * F(b[1]) + F(acc))
    return float(F(a[2]) * F(b[2]) + F(acc))


FMA = _detect_fma()
