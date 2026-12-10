"""RamPy's Whittaker-type baselines with O(n) banded solves in Rust.

RamPy builds the second-difference penalty for ALS, arPLS and Whittaker from
``np.diff(np.eye(L), 2)``, which costs O(L^2) time and memory. drPLS assembles
sparse diagonals. Both paths use SuperLU. The functions here assemble and
solve a pentadiagonal system in O(L) in Rust and fall back to the upstream
solver when the banded system requires pivoting or uses complex values.
arPLS handles flat inputs and bounds the number of iterations to 1000.
"""
from importlib import import_module
import warnings

import numpy as np
import rampy as _rampy
from numpy.linalg import norm

# rampy/__init__ star-imports the function `baseline`, which shadows the module
_bl = import_module("rampy.baseline")
_fl = import_module("rampy.filters")

from ._core import rampy as _rs

__all__ = ["als_baseline", "arPLS_baseline", "drPLS_baseline", "whittaker", "install", "uninstall"]

_up = {"als_baseline": _bl.als_baseline, "arPLS_baseline": _bl.arPLS_baseline,
       "drPLS_baseline": _bl.drPLS_baseline, "whittaker": _fl.whittaker}
_baseline_names = ("als_baseline", "arPLS_baseline", "drPLS_baseline")


def _f(a):
    return np.ascontiguousarray(a, dtype=float)


def als_baseline(y, lam, p, niter):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3 or np.iscomplexobj(y):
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
    if y.ndim != 1 or not np.isfinite(y).all():
        raise ValueError("arPLS requires a finite one-dimensional signal")
    if not np.isfinite(ratio) or ratio <= 0:
        raise ValueError("arPLS ratio must be finite and positive")
    if len(y) < 3 or np.all(y == y[0]):
        return y.astype(np.result_type(y.dtype, np.float64))
    w = np.ones(len(y))
    for _ in range(1000):
        z = whittaker(y, weights=w, Lambda=lam)
        d = y - z
        dn = d[d < 0]
        if dn.size < 2:
            return z
        s = np.std(dn)
        if s == 0 or not np.isfinite(s):
            return z
        with np.errstate(over="ignore"):
            wt = 1.0 / (1 + np.exp(2 * (d - (2 * s - np.mean(dn))) / s))
        if not np.isfinite(wt).all() or not np.any(wt) or norm(w - wt) / norm(w) < ratio:
            return z
        w = wt
    warnings.warn("arPLS did not converge in 1000 iterations", RuntimeWarning, stacklevel=2)
    return z


def drPLS_baseline(y, niter, lam, eta, ratio):
    y = np.asarray(y)
    if y.ndim != 1 or len(y) < 3 or np.iscomplexobj(y):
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
    if w.shape != (L,) or np.iscomplexobj(y) or np.iscomplexobj(w):
        return _up["whittaker"](y, weights=weights, **kwargs)
    z = _rs.whittaker(_f(w), _f(y), float(lam))
    if z is None:
        return _up["whittaker"](y, weights=weights, **kwargs)
    return z


def install():
    for k in _baseline_names:
        setattr(_bl, k, globals()[k])
        setattr(_rampy, k, globals()[k])
    _fl.whittaker = _rampy.whittaker = whittaker


def uninstall():
    for k in _baseline_names:
        setattr(_bl, k, _up[k])
        setattr(_rampy, k, _up[k])
    _fl.whittaker = _rampy.whittaker = _up["whittaker"]
