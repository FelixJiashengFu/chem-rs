import numpy as np
import pytest

from chem_rs.spectra import integrate_intensity, normalize_intensity


def test_peak_normalization_uses_absolute_max_and_keeps_the_input():
    raw = np.array([[2, -4, 1], [0, 2, 4]])
    normalized = normalize_intensity(raw, x=[0, 1, 2])
    np.testing.assert_array_equal(normalized, [[0.5, -1.0, 0.25], [0.0, 0.5, 1.0]])
    np.testing.assert_array_equal(raw, [[2, -4, 1], [0, 2, 4]])
    assert normalized.dtype == np.float64
    np.testing.assert_array_equal(normalize_intensity([2]), [1.0])


def test_area_normalization_on_a_nonuniform_shared_axis():
    x = [0, 1, 3]
    raw = [[[0, 2, 0], [0, -4, 0]], [[2, 2, 2], [0, 1, 0]]]
    normalized = normalize_intensity(raw, method="area", x=x)
    assert normalized.shape == (2, 2, 3)
    np.testing.assert_allclose(integrate_intensity(x, normalized), np.ones((2, 2)))


def test_integration_interpolates_both_bounds_and_can_remove_linear_baseline():
    x = [400, 410, 420]
    y = [2, 5, 2]
    assert integrate_intensity(x, y) == 70.0
    assert integrate_intensity(x, y, bounds=(405, 415)) == 42.5
    assert integrate_intensity(x, y, bounds=(405, 415), baseline="linear") == 7.5
    assert integrate_intensity(x, y, bounds=(400, 410)) == 35.0
    np.testing.assert_allclose(
        integrate_intensity(x, [y, [4, 2, 8]], bounds=(405, 415), baseline="linear"),
        [7.5, -10.0],
    )


def test_integration_within_one_interval():
    assert integrate_intensity([0, 2, 5], [0, 4, 10], bounds=(3, 4)) == pytest.approx(7.0)
    assert integrate_intensity(
        [0, 2, 5], [0, 4, 10], bounds=(3, 4), baseline="linear",
    ) == 0.0


@pytest.mark.parametrize("raw", [1.0, [], np.empty((2, 0))])
def test_normalization_requires_a_sample_dimension(raw):
    with pytest.raises(ValueError, match="nonempty last dimension"):
        normalize_intensity(raw)


@pytest.mark.parametrize("x, message", [
    ([1, 2], "match the last dimension"),
    ([[0, 1, 2]], "one-dimensional"),
    ([0, 1, 1], "strictly increasing"),
    ([0, 2, 1], "strictly increasing"),
    ([0, 1, np.inf], "finite"),
])
def test_axis_validation_applies_to_both_operations(x, message):
    with pytest.raises(ValueError, match=message):
        normalize_intensity([1, 2, 3], x=x)
    with pytest.raises(ValueError, match=message):
        integrate_intensity(x, [1, 2, 3])


def test_rejects_invalid_normalization_scales_and_nonfinite_intensities():
    with pytest.raises(ValueError, match="zero max scale"):
        normalize_intensity([[1, 2], [0, 0]])
    with pytest.raises(ValueError, match="zero area scale"):
        normalize_intensity([-1, 1], method="area", x=[0, 1])
    with pytest.raises(ValueError, match="finite"):
        normalize_intensity([0, np.nan])
    with pytest.raises(ValueError, match="real numbers"):
        normalize_intensity(np.array([1 + 1j]))
    with pytest.raises(ValueError, match="at least two samples"):
        normalize_intensity([1, 2], method="area")
    with pytest.raises(ValueError, match="at least two samples"):
        integrate_intensity([0], [1])
    with pytest.raises(ValueError, match="method"):
        normalize_intensity([1, 2], method="sum")


@pytest.mark.parametrize("bounds, message", [
    ((1,), "pair"),
    ((0, 1, 2), "pair"),
    ((0, np.inf), "finite"),
    ((1, 1), "strictly increasing"),
    ((2, 1), "strictly increasing"),
    ((-1, 1), "inside"),
    ((0, 3), "inside"),
])
def test_rejects_invalid_integration_bounds(bounds, message):
    with pytest.raises(ValueError, match=message):
        integrate_intensity([0, 1, 2], [1, 2, 3], bounds=bounds)


def test_rejects_invalid_baseline_and_unrepresentable_area():
    with pytest.raises(ValueError, match="baseline"):
        integrate_intensity([0, 1], [1, 2], baseline="spline")
    with pytest.raises(ValueError, match="finite float64 range"):
        integrate_intensity([0, 3], [1e308, 1e308])
