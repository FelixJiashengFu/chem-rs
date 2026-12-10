"""Regression cases for malformed and boundary inputs at the native bindings."""

import struct

import numpy as np
import pytest

from chem_rs import numpress
from chem_rs._core import chemotools, impedance, jarvis, matchms, morfeus, nmrsim, pymbar, xyz2graph


@pytest.mark.parametrize("count", [1, 2, 3])
def test_numpress_linear_zero_values(count):
    data = np.zeros(count)
    np.testing.assert_array_equal(numpress.decode_linear(numpress.encode_linear(data)), data)


def test_numpress_linear_reference_singleton():
    data = np.array([100.0])
    scale = (2**31 - 1) // 100  # reference MSNumpress.cpp optimalLinearFixedPoint
    assert numpress.encode_linear(data).tobytes() == struct.pack(">d", scale) + struct.pack("<I", 100 * scale)


@pytest.mark.parametrize("encode", [numpress.encode_linear, numpress.encode_slof, numpress.encode_pic])
@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1.0])
def test_numpress_rejects_unencodable_values(encode, value):
    with pytest.raises(ValueError, match="finite"):
        encode([value])


def test_numpress_rejects_invalid_headers_and_truncated_slof():
    with pytest.raises(ValueError, match="incomplete SLOF"):
        numpress.decode_slof(numpress.encode_slof([1.0]).tobytes()[:-1])
    with pytest.raises(ValueError, match="invalid fixed point"):
        numpress.decode_slof(bytes(10))
    with pytest.raises(ValueError, match="invalid fixed point"):
        numpress.decode_linear(bytes(12))
    with pytest.raises(OverflowError):
        numpress.encode_linear([2**32], 1.0)


def test_native_nmr_rejects_invalid_spin_systems():
    with pytest.raises(ValueError, match="coupling matrix"):
        nmrsim.peaklist([1.0, 2.0], [[0.0]])
    with pytest.raises(ValueError, match="must be finite"):
        nmrsim.peaklist_batch([([1.0], [[0.0]]), ([float("nan")], [[0.0]])])


def test_native_band_solver_validates_shapes_and_preserves_failed_rows():
    x = np.array([[2.0, 3.0, 4.0]])
    w = np.zeros(3)
    with pytest.raises(ValueError, match="band matrix"):
        chemotools.smooth(x, w, np.zeros((2, 3)), 1.0)
    with pytest.raises(ValueError, match="n weights"):
        chemotools.calculate_baseline(x[0], w[:-1], np.zeros((3, 3)), 1.0, 1, "asls", 0.01)
    corrected, failed = chemotools.correct(x, w, np.zeros((3, 3)), 1.0, 1, "asls", 0.01)
    np.testing.assert_array_equal(corrected, x)
    assert failed == [0]


def test_native_impedance_rejects_malformed_program_even_for_empty_batch():
    with pytest.raises(ValueError, match="parameter slot"):
        impedance.simulate([(0, 0, [(1, 0.5)])], np.empty((0, 2)), np.array([100.0]))
    with pytest.raises(ValueError, match="circuit operation"):
        impedance.simulate([(0, 256, [(1, 0.0)])], np.empty((0, 2)), np.array([100.0]))


def test_native_scoring_rejects_incompatible_arrays():
    one = np.ones(1)
    two = np.ones(2)
    with pytest.raises(ValueError, match="same length"):
        pymbar.statistical_inefficiency(one, two, False, 3.0)
    with pytest.raises(ValueError, match="same length"):
        matchms.pair(one, two, one, one, 0.1, 0, 1, [0])
    with pytest.raises(ValueError, match="one precursor"):
        matchms.matrix([(one, one)], [(one, one)], [], [], 0.1, 0, 1, True, True)
    with pytest.raises(ValueError, match="same number"):
        matchms.matrix([(one, one)], [], [], [], 0.1, 0, 1, False, True)


def test_native_geometry_rejects_misaligned_arrays_and_accepts_empty_grid():
    with pytest.raises(ValueError, match="shape"):
        xyz2graph.bonds(np.zeros((2, 2)), np.ones(2))
    with pytest.raises(ValueError, match="one radius"):
        morfeus.buried_mask(np.zeros((1, 3)), np.zeros((2, 3)), np.ones(1), 1.0)
    with pytest.raises(ValueError, match="cone table"):
        morfeus.cone_search(np.zeros(1), np.zeros((1, 3)), 1.0, False, np.zeros((1, 3)))
    points, mask = morfeus.buried_grid(1.0, 0, (0.0, 0.0, 0.0), np.zeros((0, 3)), np.ones(0))
    assert points.shape == (0, 3) and mask.size == 0


def test_native_jarvis_rejects_invalid_neighbor_ids():
    bond = np.zeros((1, 2))
    with pytest.raises(ValueError, match="index out of range"):
        jarvis.ddf(2, np.array([[2, 0]], dtype=np.int64), np.array([1, 1], dtype=np.int64), bond, bond, bond, False)
