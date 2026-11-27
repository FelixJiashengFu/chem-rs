"""Fast timeseries analysis for pymbar (tested with 4.0).

``statistical_inefficiency`` evaluates the correlation function one lag at a
time with a NumPy expression per lag, and ``detect_equilibration`` calls it
once per possible start of the production region, which is quadratic or
worse in the series length (2.3 s for 20,000 samples; alchemlyb runs it for
every lambda window). Both loops run in Rust here with NumPy's pairwise
summation for every sum, so the results are identical, including the
float32 arrays ``detect_equilibration`` uses internally.

* ``statistical_inefficiency``, ``detect_equilibration``,
  ``subsample_correlated_data``, ``integrated_autocorrelation_time`` —
  drop-ins (``install()`` patches ``pymbar.timeseries``, which also covers
  alchemlyb's ``equilibrium_detection`` and ``statistical_inefficiency``).
"""
import types

import numpy as np
from pymbar import timeseries as _ts
from pymbar.utils import ParameterError

from ._core import pymbar as _rs

__all__ = ["statistical_inefficiency", "detect_equilibration", "subsample_correlated_data",
           "integrated_autocorrelation_time", "install", "uninstall"]

_NAMES = ("statistical_inefficiency", "detect_equilibration", "subsample_correlated_data",
          "integrated_autocorrelation_time")
_up = {k: getattr(_ts, k) for k in _NAMES}
_ZERO = "Sample covariance sigma_AB^2 = 0 -- cannot compute statistical inefficiency"


def _plain(x):
    return isinstance(x, np.ndarray) and x.dtype == np.float64 and x.ndim == 1


def statistical_inefficiency(A_n, B_n=None, fast=False, mintime=3, fft=False):
    """Drop-in ``pymbar.timeseries.statistical_inefficiency``."""
    if fft and B_n is None:
        return _up["statistical_inefficiency"](A_n, B_n, fast, mintime, fft)
    a = np.array(A_n)
    b = np.array(B_n) if B_n is not None else np.array(a)
    if not (_plain(a) and _plain(b) and a.shape == b.shape and a.size >= 2 and type(mintime) in (int, float)):
        return _up["statistical_inefficiency"](A_n, B_n, fast, mintime, fft)
    g = _rs.statistical_inefficiency(np.ascontiguousarray(a), np.ascontiguousarray(b), bool(fast), float(mintime))
    if g is None:
        raise ParameterError(_ZERO)
    return np.float64(g[0]) if g[1] else g[0]


statistical_inefficiency.__doc__ = _up["statistical_inefficiency"].__doc__


def detect_equilibration(A_t, fast=True, nskip=1):
    """Drop-in ``pymbar.timeseries.detect_equilibration``."""
    if not (_plain(A_t) and type(nskip) is int and nskip >= 1 and A_t.size >= 3):
        return _up["detect_equilibration"](A_t, fast, nskip)
    T = A_t.size
    if A_t.std() == 0.0:
        return 0, 1, 1
    g, ok = _rs.equilibration_scan(np.ascontiguousarray(A_t), bool(fast), nskip)
    g_t = np.ones([T - 1], np.float32)
    Neff_t = np.ones([T - 1], np.float32)
    t = np.arange(0, T - 1, nskip)
    vals = np.where(ok, g, (T - t + 1).astype(np.float64))
    g_t[t] = vals  # cast to float32 on assignment, as upstream
    Neff_t[t] = (T - t + 1).astype(np.float32) / g_t[t]
    Neff_max = Neff_t.max()
    t = Neff_t.argmax()
    g = g_t[t]
    return t, g, Neff_max


detect_equilibration.__doc__ = _up["detect_equilibration"].__doc__


def _clone(name):
    f = _up[name]
    g = types.FunctionType(f.__code__, {**_ts.__dict__, "statistical_inefficiency": statistical_inefficiency},
                           name, f.__defaults__)
    g.__doc__ = f.__doc__
    return g


subsample_correlated_data = _clone("subsample_correlated_data")
integrated_autocorrelation_time = _clone("integrated_autocorrelation_time")


def _alchemlyb():
    try:
        from alchemlyb.preprocessing import subsampling
    except ImportError:
        return None
    return subsampling


def install():
    _ts.statistical_inefficiency = statistical_inefficiency
    _ts.detect_equilibration = detect_equilibration
    sub = _alchemlyb()
    if sub is not None:
        sub._statistical_inefficiency = statistical_inefficiency
        sub._detect_equilibration = detect_equilibration


def uninstall():
    for k in ("statistical_inefficiency", "detect_equilibration"):
        setattr(_ts, k, _up[k])
    sub = _alchemlyb()
    if sub is not None:
        sub._statistical_inefficiency = _up["statistical_inefficiency"]
        sub._detect_equilibration = _up["detect_equilibration"]
