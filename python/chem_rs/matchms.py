"""Rust spectrum similarity for ``matchms`` (tested with matchms 1.0.0).

``CosineGreedy`` and ``ModifiedCosineGreedy`` here are subclasses of the
matchms classes. Peaks are preprocessed by matchms' own functions (precursor
removal, noise cut-off, the same warnings and assertions), and the peak
matching, greedy assignment and normalisation run in Rust. ``matrix()``
preprocesses each spectrum once and scores all pairs on all cores (matchms
preprocesses inside every pair and runs single-threaded).

matchms compiles its scoring with numba ``fastmath=True``, which lets LLVM
reorder float sums, so scores agree to ~1e-15 relative rather than bit for
bit; matched-peak counts agree exactly.
"""
import logging

import numpy as np
from matchms.scores import Scores
from matchms.similarity import cosine_greedy as _cg
from matchms.similarity import modified_cosine_greedy as _mcg
from matchms.similarity._precursor_validation import get_valid_precursor_mz
from matchms.similarity.spectrum_similarity_functions import _preprocess_peak_array, _process_spectrum_peaks

from ._core import matchms as _rs

__all__ = ["CosineGreedy", "ModifiedCosineGreedy"]

_log = logging.getLogger("matchms")


def _cols(a):
    return np.ascontiguousarray(a[:, 0], dtype=np.float64), np.ascontiguousarray(a[:, 1], dtype=np.float64)


class _Matrix:
    def _prep(self, s):
        raise NotImplementedError

    def matrix(self, spectra_1, spectra_2=None, score_fields=None, progress_bar=True):
        spectra_2, is_symmetric = self._prepare_inputs(spectra_1, spectra_2)
        selected = self._resolve_score_fields(score_fields)
        a = [self._prep(s) for s in spectra_1]
        b = a if is_symmetric else [self._prep(s) for s in spectra_2]
        sc, mt = _rs.matrix([x[0] for x in a], [x[0] for x in b], [x[1] for x in a], [x[1] for x in b],
                            float(self.tolerance), float(self.mz_power), float(self.intensity_power),
                            self._modified, bool(is_symmetric and self.is_commutative))
        result = self._create_dense_result(len(spectra_1), len(spectra_2), selected)
        if "score" in result:
            result["score"][...] = sc
        if "matches" in result:
            result["matches"][...] = mt
        return Scores(result)


class CosineGreedy(_Matrix, _cg.CosineGreedy):
    """``matchms.similarity.CosineGreedy`` with Rust scoring."""
    _modified = False

    def _prep(self, s):
        peaks = _process_spectrum_peaks(s, remove_precursor=self.remove_precursor,
                                        offset_to_precursor=self.offset_to_precursor, noise_cutoff=self.noise_cutoff)
        return _cols(peaks), 0.0

    def pair(self, spectrum_1, spectrum_2):
        (p1, _), (p2, _) = self._prep(spectrum_1), self._prep(spectrum_2)
        r = _rs.pair(p1[0], p1[1], p2[0], p2[1], float(self.tolerance), float(self.mz_power),
                     float(self.intensity_power), [0.0])
        return np.asarray(r, dtype=self.score_datatype)


class ModifiedCosineGreedy(_Matrix, _mcg.ModifiedCosineGreedy):
    """``matchms.similarity.ModifiedCosineGreedy`` with Rust scoring."""
    _modified = True

    def _prep(self, s):
        prec = get_valid_precursor_mz(s, _log)
        peaks = _preprocess_peak_array(s.peaks.to_numpy, precursor_mz=prec, remove_precursor=self.remove_precursor,
                                       offset_to_precursor=self.offset_to_precursor, noise_cutoff=self.noise_cutoff)
        return _cols(peaks), prec

    def pair(self, spectrum_1, spectrum_2):
        (p1, m1), (p2, m2) = self._prep(spectrum_1), self._prep(spectrum_2)
        shift = m1 - m2
        shifts = [0.0] if abs(shift) <= self.tolerance else [0.0, float(shift)]
        r = _rs.pair(p1[0], p1[1], p2[0], p2[1], float(self.tolerance), float(self.mz_power),
                     float(self.intensity_power), shifts)
        return np.asarray(r, dtype=self.score_datatype)
