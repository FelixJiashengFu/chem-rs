import numpy as np
import pytest

from chem_rs import diffraction


def test_bragg_law_reference_values_and_units():
    spacing = diffraction.d_spacing(60.0, 2.0)
    assert isinstance(spacing, float)
    assert spacing == pytest.approx(2.0)
    assert diffraction.d_spacing(60.0, 0.2) == pytest.approx(0.2)
    assert diffraction.d_spacing(60.0, 2.0, order=np.int64(2)) == pytest.approx(4.0)
    angle = diffraction.two_theta(2.0, 2.0)
    assert isinstance(angle, float)
    assert angle == pytest.approx(60.0)
    assert diffraction.two_theta(4.0, 2.0, order=2) == pytest.approx(60.0)
    assert diffraction.two_theta(1.0, 2.0) == 180.0


def test_broadcasting_and_roundtrip():
    angles = np.array([[20.0], [80.0], [150.0]])
    wavelengths = np.array([1.5406, 0.7093])
    spacing = diffraction.d_spacing(angles, wavelengths)
    assert spacing.shape == (3, 2)
    np.testing.assert_allclose(diffraction.two_theta(spacing, wavelengths), np.broadcast_to(angles, (3, 2)))
    assert diffraction.d_spacing([45.0], 1.0).shape == (1,)
    assert diffraction.two_theta(np.empty((0, 2)), 1.0).shape == (0, 2)


def test_large_units_do_not_overflow_intermediate_product():
    assert diffraction.d_spacing(180.0, 1e308, order=2) == 1e308
    assert diffraction.two_theta(1e308, 1e308, order=2) == 180.0


@pytest.mark.parametrize("angle", [0, -2, 181, np.nan, np.inf, 10 + 1j])
def test_invalid_angles(angle):
    with pytest.raises(ValueError, match="two_theta_deg"):
        diffraction.d_spacing(angle, 1.0)


@pytest.mark.parametrize("value", [0, -1, np.nan, np.inf, 2j])
def test_invalid_lengths(value):
    with pytest.raises(ValueError, match="wavelength"):
        diffraction.d_spacing(45.0, value)
    with pytest.raises(ValueError, match="d_spacing"):
        diffraction.two_theta(value, 1.0)


@pytest.mark.parametrize("order", [0, -1, 1.5, True, [2]])
def test_invalid_order(order):
    with pytest.raises((TypeError, ValueError), match="order"):
        diffraction.d_spacing(45.0, 1.0, order=order)


def test_infeasible_reflection():
    with pytest.raises(ValueError, match="too small"):
        diffraction.two_theta([1.5, 0.5], 2.0)
