"""Rust Whittaker smoother and baselines for ``chemotools`` (tested with 0.5).

``AsLs``, ``AirPls``, ``ArPls`` and ``WhittakerSmooth`` here are subclasses
of the chemotools estimators (same parameters, same sklearn behaviour) whose
``banded`` solver path runs in Rust: a pentadiagonal Cholesky that follows
LAPACK ``dpbtf2`` and NumPy's pairwise sums, with all spectra of a block
processed in parallel. ``solver_type="sparse"``, unusual inputs and any
non-positive-definite system fall back to chemotools.

Results agree with chemotools to round-off (~1e-12 relative); they are not
bit-identical because LAPACK/BLAS and NumPy's SIMD ``exp`` round differently.

``install()`` / ``uninstall()`` swap the classes in ``chemotools.baseline``
and ``chemotools.smooth``.
"""
import numpy as np
import chemotools.baseline as _bl
import chemotools.smooth as _sm
from chemotools.utils._whittaker_solvers import BandedSolver

from ._core import chemotools as _rs

__all__ = ["AsLs", "AirPls", "ArPls", "WhittakerSmooth", "install", "uninstall"]

_up = {"AsLs": _bl.AsLs, "AirPls": _bl.AirPls, "ArPls": _bl.ArPls, "WhittakerSmooth": _sm.WhittakerSmooth}


def _usable(est, solver, X):
    return (type(solver) is BandedSolver and X.dtype == np.float64 and X.ndim == 2 and X.shape[1] >= 1
            and getattr(est, "DtD_", None) is not None and est.DtD_.shape == (3, X.shape[1]))


def _iters(v):
    return int(v) if isinstance(v, (int, np.integer)) and not isinstance(v, bool) and v >= 1 else None


class _FastBaseline:
    _rs_name = ""

    def _rs_param(self):
        return 0.0

    def _compute_warmstart_weights(self, X, solver):
        n = _iters(self.nr_iterations)
        if n is None or not _usable(self, solver, X):
            return super()._compute_warmstart_weights(X, solver)
        x0 = np.ascontiguousarray(X[0])
        r = _rs.calculate_baseline(x0, np.ones_like(x0), self.DtD_, float(solver.lam), n, self._rs_name,
                                   float(self._rs_param()))
        if r is None:
            return super()._compute_warmstart_weights(X, solver)
        return r[1]

    def _apply_baseline_correction(self, X, solver):
        a, b = _iters(self.nr_iterations), _iters(self.max_iter_after_warmstart)
        if a is None or b is None or not _usable(self, solver, X):
            return super()._apply_baseline_correction(X, solver)
        out, bad = _rs.correct(np.ascontiguousarray(X), np.ascontiguousarray(self.w_init_, dtype=float), self.DtD_,
                               float(solver.lam), min(a, b), self._rs_name, float(self._rs_param()))
        out = out.astype(X.dtype, copy=False)
        if bad:
            out[bad] = super()._apply_baseline_correction(X[bad], solver)
        return out


class AsLs(_FastBaseline, _bl.AsLs):
    __doc__ = _bl.AsLs.__doc__
    _rs_name = "asls"

    def _rs_param(self):
        return self.penalty


class AirPls(_FastBaseline, _bl.AirPls):
    __doc__ = _bl.AirPls.__doc__
    _rs_name = "airpls"


class ArPls(_FastBaseline, _bl.ArPls):
    __doc__ = _bl.ArPls.__doc__
    _rs_name = "arpls"

    def _rs_param(self):
        return self.ratio


class WhittakerSmooth(_sm.WhittakerSmooth):
    __doc__ = _sm.WhittakerSmooth.__doc__

    def _transform_block(self, X_block):
        w = np.asarray(self.weights_, dtype=float)
        if not _usable(self, self.solver_, X_block) or w.shape != (X_block.shape[1],):
            return super()._transform_block(X_block)
        out, bad = _rs.smooth(np.ascontiguousarray(X_block), np.ascontiguousarray(w), self.DtD_, float(self.solver_.lam))
        if bad:
            out[bad] = super()._transform_block(X_block[bad])
        return out


# sklearn's get_params/clone introspect __init__ of the class itself: keep the upstream signatures.
for _c in (AsLs, AirPls, ArPls, WhittakerSmooth):
    _c.__init__ = _c.__mro__[2 if _c is not WhittakerSmooth else 1].__init__


def install():
    _bl.AsLs, _bl.AirPls, _bl.ArPls = AsLs, AirPls, ArPls
    _sm.WhittakerSmooth = WhittakerSmooth


def uninstall():
    _bl.AsLs, _bl.AirPls, _bl.ArPls = _up["AsLs"], _up["AirPls"], _up["ArPls"]
    _sm.WhittakerSmooth = _up["WhittakerSmooth"]
