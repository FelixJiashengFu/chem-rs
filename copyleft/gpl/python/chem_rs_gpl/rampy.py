"""RamPy's Whittaker-type baselines with O(n) banded solves in Rust.

RamPy builds the second-difference penalty from a dense ``np.diff(np.eye(L), 2)``,
which costs O(L^2) time and memory per call, then solves with SuperLU. The
functions here keep RamPy's control flow (weights, stopping rules, warnings)
and replace the matrix assembly and solve with a pentadiagonal elimination in
Rust. Results agree with RamPy to round-off (about 1e-12 of the signal scale).
If a system is not safely solvable without pivoting, RamPy's own function runs.
"""
import sys

import numpy as np
import rampy as _rampy
import rampy.filters  # noqa: F401
from numpy.linalg import norm

# rampy/__init__ star-imports the function `baseline`, which shadows the module
_bl = sys.modules["rampy.baseline"]
_fl = sys.modules["rampy.filters"]

from ._core import rampy as _rs

__all__ = ["als_baseline", "arPLS_baseline", "drPLS_baseline", "whittaker", "install", "uninstall"]

_up = {"als_baseline": _bl.als_baseline, "arPLS_baseline": _bl.arPLS_baseline,
       "drPLS_baseline": _bl.drPLS_baseline, "whittaker": _fl.whittaker}


def _f(a):
    return np.ascontiguousarray(a, dtype=float)


def als_baseline(y, lam, p, niter):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3:
        return _up["als_baseline"](y, lam, p, niter)
    L = len(y)
    w = np.ones(L)
    z = None
    for _ in range(niter):
        z = _rs.whittaker(_f(w), _f(y), float(lam))
        if z is None:
            return _up["als_baseline"](y, lam, p, niter)
        w = p * (y > z) + (1 - p) * (y < z)
    if z is None:
        return _up["als_baseline"](y, lam, p, niter)
    return z


def arPLS_baseline(y, lam, ratio):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3:
        return _up["arPLS_baseline"](y, lam, ratio)
    N = len(y)
    w = np.ones(N)
    while True:
        z = _rs.whittaker(_f(w), _f(y), float(lam))
        if z is None:
            return _up["arPLS_baseline"](y, lam, ratio)
        d = y - z
        dn = d[d < 0]
        m = np.mean(dn)
        s = np.std(dn)
        wt = 1.0 / (1 + np.exp(2 * (d - (2 * s - m)) / s))
        if norm(w - wt) / norm(w) < ratio:
            break
        w = wt
    return z


def drPLS_baseline(y, niter, lam, eta, ratio):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3:
        return _up["drPLS_baseline"](y, niter, lam, eta, ratio)
    L = len(y)
    w = np.ones(L)
    Z = w
    for _ in range(niter):
        Z_prev = Z
        Z = _rs.drpls(_f(w), _f(y), float(lam), float(eta))
        if Z is None:
            return _up["drPLS_baseline"](y, niter, lam, eta, ratio)
        if np.linalg.norm(Z - Z_prev) > ratio:
            d = y - Z
            d_negative = d[d < 0]
            sigma_negative = np.std(d_negative)
            mean_negative = np.mean(d_negative)
            w = 0.5 * (1 - np.exp(_) * (d - (-mean_negative + 2 * sigma_negative)) / sigma_negative
                       / (1 + np.abs(np.exp(_) * (d - (-mean_negative + 2 * sigma_negative)) / sigma_negative)))
        else:
            break
    return Z


def whittaker(y, weights=None, **kwargs):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3:
        return _up["whittaker"](y, weights=weights, **kwargs)
    lam = kwargs.get("Lambda", 1.0 * 10**5)
    L = len(y)
    w = np.ones(L) if weights is None else np.asarray(weights)
    if w.shape != (L,):
        return _up["whittaker"](y, weights=weights, **kwargs)
    z = _rs.whittaker(_f(w), _f(y), float(lam))
    if z is None:
        return _up["whittaker"](y, weights=weights, **kwargs)
    return z


def install():
    for k in ("als_baseline", "arPLS_baseline", "drPLS_baseline"):
        setattr(_bl, k, globals()[k])
    _fl.whittaker = _rampy.whittaker = whittaker


def uninstall():
    for k in ("als_baseline", "arPLS_baseline", "drPLS_baseline"):
        setattr(_bl, k, _up[k])
    _fl.whittaker = _rampy.whittaker = _up["whittaker"]
