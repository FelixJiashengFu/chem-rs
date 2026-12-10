"""NumPy helpers for sampled intensity data, with the spectral dimension last."""

from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray


__all__ = ["normalize_intensity", "integrate_intensity"]


def _real_array(values, name):
    try:
        arr = np.asarray(values)
        if np.iscomplexobj(arr):
            raise ValueError("complex values")
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            arr = arr.astype(np.float64, copy=False)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must be a rectangular array of real numbers") from exc
    if not np.isfinite(arr).all():
        raise ValueError(f"{name} must contain only finite values")
    return arr


def _intensities(values):
    y = _real_array(values, "intensities")
    if y.ndim == 0 or y.shape[-1] == 0:
        raise ValueError("intensities must have a nonempty last dimension")
    return y


def _spectral_axis(values, samples):
    x = _real_array(values, "x")
    if x.ndim != 1 or x.size != samples:
        raise ValueError("x must be one-dimensional and match the last dimension of intensities")
    if np.any(x[1:] <= x[:-1]):
        raise ValueError("x must be strictly increasing")
    return x


def _trapezoid(x, y):
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        midpoints = 0.5 * y[..., :-1] + 0.5 * y[..., 1:]
        area = np.sum(midpoints * np.diff(x), axis=-1)
    if not np.isfinite(area).all():
        raise ValueError("integral exceeds the finite float64 range")
    return area


def normalize_intensity(
    intensities: ArrayLike,
    *,
    method: Literal["max", "area"] = "max",
    x: ArrayLike | None = None,
) -> NDArray[np.float64]:
    """Return float64 intensities normalized along the last dimension.

    With ``method="max"``, divide each spectrum by its maximum absolute
    intensity. With ``method="area"``, divide by its signed trapezoidal area
    so the result integrates to one. Area normalization requires at least
    two samples and a shared, strictly increasing one-dimensional ``x``
    axis. If supplied for max normalization, ``x`` must have the same shape
    and ordering. Leading dimensions index spectra in a batch.

    Raise ``ValueError`` for non-finite values, invalid shapes or axes, and
    any zero or non-finite normalization scale. Inputs are left intact.
    """
    if method not in ("max", "area"):
        raise ValueError("method must be 'max' or 'area'")

    y = _intensities(intensities)
    if x is not None:
        x = _spectral_axis(x, y.shape[-1])
    if method == "area":
        if x is None or x.size < 2:
            raise ValueError("area normalization requires x with at least two samples")
        scale = _trapezoid(x, y)
    else:
        scale = np.max(np.abs(y), axis=-1)
    if np.any(scale == 0):
        raise ValueError(f"cannot normalize a spectrum with zero {method} scale")

    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        normalized = y / scale[..., None]
    if not np.isfinite(normalized).all():
        raise ValueError("normalized intensity exceeds the finite float64 range")
    return normalized


def _fraction(value, start, end):
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        width = end - start
        if not np.isfinite(width):
            raise ValueError("interval width exceeds the finite float64 range")
        return (value - start) / width


def _interpolate(x, y, value):
    upper = np.searchsorted(x, value)
    if x[upper] == value:
        return y[..., upper]
    lower = upper - 1
    fraction = _fraction(value, x[lower], x[upper])
    with np.errstate(over="ignore", invalid="ignore", under="ignore"):
        return (1 - fraction) * y[..., lower] + fraction * y[..., upper]


def _clip(x, y, bounds):
    bounds = _real_array(bounds, "bounds")
    if bounds.shape != (2,):
        raise ValueError("bounds must be a pair of coordinates")
    lower, upper = bounds
    if not x[0] <= lower < upper <= x[-1]:
        raise ValueError("bounds must be strictly increasing and inside x")

    first = np.searchsorted(x, lower, side="right")
    last = np.searchsorted(x, upper, side="left")
    inner_x = x[first:last]
    lower_y = _interpolate(x, y, lower)
    upper_y = _interpolate(x, y, upper)
    return (
        np.concatenate(([lower], inner_x, [upper])),
        np.concatenate((lower_y[..., None], y[..., first:last], upper_y[..., None]), axis=-1),
    )


def integrate_intensity(
    x: ArrayLike,
    intensities: ArrayLike,
    *,
    bounds: tuple[float, float] | None = None,
    baseline: Literal["linear"] | None = None,
) -> float | NDArray[np.float64]:
    """Integrate intensity over an increasing coordinate axis using trapezoids.

    Use ``bounds=(lower, upper)`` to integrate part of the measured domain,
    with linear interpolation at each boundary. Use ``baseline="linear"``
    to subtract the line connecting the two integration endpoints before
    integrating. The result is a signed area, in intensity times axis
    units. For a single spectrum return a float. For a batch return an
    array shaped like the leading dimensions of ``intensities``.

    The shared one-dimensional axis must be finite, strictly increasing,
    and match the last dimension of ``intensities`` with at least two samples.
    Bounds must be finite, increasing and contained in the measured domain.
    """
    if baseline not in (None, "linear"):
        raise ValueError("baseline must be None or 'linear'")

    y = _intensities(intensities)
    x = _spectral_axis(x, y.shape[-1])
    if x.size < 2:
        raise ValueError("integration requires at least two samples")
    if bounds is not None:
        x, y = _clip(x, y, bounds)
    if baseline == "linear":
        fraction = _fraction(x, x[0], x[-1])
        with np.errstate(over="ignore", invalid="ignore", under="ignore"):
            line = (1 - fraction) * y[..., :1] + fraction * y[..., -1:]
            y = y - line

    area = _trapezoid(x, y)
    return float(area) if y.ndim == 1 else area
