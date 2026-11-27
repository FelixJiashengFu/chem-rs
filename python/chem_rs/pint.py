"""Hot-loop unit conversion for ``pint`` (tested with Pint 0.24.4).

A scalar ``Quantity(x, "kJ/mol").to("kcal/mol")`` costs ~45 µs, nearly all of
it Python object and container bookkeeping; array conversions are already a
single NumPy multiply. A Rust port would not change that, so this module
just removes the bookkeeping from repeated conversions:

``converter(src, dst)`` returns ``f(x)`` that gives exactly
``Quantity(x, src).to(dst).magnitude`` (pint computes ``x * factor``, and
``f`` multiplies by the very same cached factor). Offset units such as
``degC`` are not multiplicative; for those ``f`` calls pint each time.
"""
import pint as _pint

__all__ = ["converter"]


def converter(src, dst, ureg=None):
    ureg = ureg or _pint.get_application_registry()
    q = ureg.Quantity(1.0, src)
    d = ureg.Quantity(1.0, dst)
    if q._is_multiplicative and d._is_multiplicative:
        factor = ureg._get_conversion_factor(q._units, d._units)
        if isinstance(factor, Exception):
            raise factor

        def f(x, _k=factor):
            return x * _k
    else:
        Q = ureg.Quantity

        def f(x):
            return Q(x, src).to(dst).magnitude
    f.__doc__ = "Convert magnitudes from {!s} to {!s}.".format(q.units, d.units)
    return f
