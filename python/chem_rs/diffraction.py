"""Convert diffraction peak positions with Bragg's law, nλ = 2d sin θ.

Angles use degrees and refer to the measured scattering angle 2θ. Wavelength
and plane spacing use the same length unit, such as ångströms. These functions
convert peak positions for a specified diffraction order and wavelength.
"""

from math import frexp
from operator import index

import numpy as np

__all__ = ["d_spacing", "two_theta"]


def _positive_array(value, name):
    values = np.asarray(value)
    if np.iscomplexobj(values):
        raise ValueError(f"{name} must be real")
    values = values.astype(np.float64, copy=False)
    if np.any(~np.isfinite(values) | (values <= 0)):
        raise ValueError(f"{name} must be positive and finite")
    return values


def _order_factor(order):
    if isinstance(order, (bool, np.bool_)):
        raise TypeError("order must be a positive integer")
    try:
        n = index(order)
    except TypeError:
        raise TypeError("order must be a positive integer") from None
    if n <= 0:
        raise ValueError("order must be a positive integer")
    try:
        return frexp(n)
    except OverflowError:
        raise ValueError("order exceeds the floating-point range") from None


def _bragg_ratio(wavelength, denominator, order):
    # Calculate nλ / (2 * denominator) with separate powers of two so that
    # a large wavelength or a small denominator need not overflow en route.
    order_mantissa, order_exponent = _order_factor(order)
    wavelength_mantissa, wavelength_exponent = np.frexp(wavelength)
    denominator_mantissa, denominator_exponent = np.frexp(denominator)
    with np.errstate(over="ignore", under="ignore", divide="ignore"):
        return np.ldexp(
            wavelength_mantissa * order_mantissa / denominator_mantissa,
            wavelength_exponent + order_exponent - denominator_exponent - 1,
        )


def d_spacing(two_theta_deg, wavelength, *, order=1):
    """Return d-spacings in the same length unit as ``wavelength``.

    ``two_theta_deg`` must be in (0, 180]. Inputs broadcast following NumPy
    rules. Two scalar inputs produce a float. ``order`` is a positive integer.
    """
    angle = _positive_array(two_theta_deg, "two_theta_deg")
    wavelength = _positive_array(wavelength, "wavelength")
    if np.any(angle > 180):
        raise ValueError("two_theta_deg must be at most 180 degrees")
    sine = np.sin(angle * (np.pi / 360.0))
    spacing = _bragg_ratio(wavelength, sine, order)
    if np.any(~np.isfinite(spacing) | (spacing <= 0)):
        raise ValueError("d-spacing exceeds the positive floating-point range")
    return float(spacing) if spacing.ndim == 0 else spacing


def two_theta(d_spacing, wavelength, *, order=1):
    """Return the scattering angle 2θ in degrees from d-spacing.

    ``d_spacing`` and ``wavelength`` use the same unit. The order and spacing
    must allow a reflection, with nλ / (2d) at most one. Inputs broadcast
    following NumPy rules. Two scalar inputs produce a float.
    """
    spacing = _positive_array(d_spacing, "d_spacing")
    wavelength = _positive_array(wavelength, "wavelength")
    sine = _bragg_ratio(wavelength, spacing, order)
    if np.any(sine > 1):
        raise ValueError("d_spacing is too small for this wavelength and diffraction order")
    if np.any(sine <= 0):
        raise ValueError("scattering angle exceeds the positive floating-point range")
    angle = 2.0 * np.rad2deg(np.arcsin(sine))
    return float(angle) if angle.ndim == 0 else angle
