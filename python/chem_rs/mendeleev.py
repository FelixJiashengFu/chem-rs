"""Fast element access for ``mendeleev`` (tested with mendeleev 1.4.0).

``mendeleev.element("Fe")`` takes ~200 ms: SQLAlchemy eagerly loads ~19 000
ORM rows (isotopes, ionization energies, screening constants ...) from
SQLite on every call. The cost is the ORM, not arithmetic, so a Rust port
would not help; what helps is not repeating the query:

* ``element(ids)`` — same signature and errors as mendeleev's, but each
  element is loaded once per process and then returned from a cache (the
  objects are fully loaded and detached, so they behave the same; they are
  shared, so don't mutate them).
* ``install()`` / ``uninstall()`` — make ``mendeleev.element`` cached.
* ``properties(ids, columns)`` — NumPy/pandas lookup of many elements x many
  columns from ``fetch_table("elements")`` in one call (new), for
  featurising thousands of compositions without ORM objects.
"""
import functools

import mendeleev as _m
from mendeleev import mendeleev as _mm

__all__ = ["element", "install", "uninstall", "properties", "cache_clear"]

_upstream_get = _mm._get_element
_upstream_element = _mm.element


@functools.lru_cache(maxsize=None)
def _cached(ids, kind):
    return _upstream_get(ids)


def _get_element(ids):
    # key on the type too, so element(1) and element(True) stay distinct
    return _cached(ids, type(ids))


def element(ids):
    """Drop-in for ``mendeleev.element`` with a per-process cache."""
    if isinstance(ids, (list, tuple)):
        return [_get_element(i) for i in ids]
    elif isinstance(ids, (str, int)):
        return _get_element(ids)
    raise ValueError("Expected a <list>, <tuple>, <str> or <int>, got: {0!r}".format(type(ids)))


def cache_clear():
    _cached.cache_clear()


def install():
    _mm._get_element = _get_element
    _mm.element = element
    _m.element = element


def uninstall():
    _mm._get_element = _upstream_get
    _mm.element = _upstream_element
    _m.element = _upstream_element


_table = None


def properties(ids, columns):
    """DataFrame with one row per identifier (symbol, name or atomic number)
    and the requested columns of mendeleev's ``elements`` table."""
    global _table
    if _table is None:
        from mendeleev.fetch import fetch_table
        t = fetch_table("elements")
        _table = (t, {s: i for i, s in enumerate(t["symbol"])}, {n: i for i, n in enumerate(t["name"])},
                  {int(z): i for i, z in enumerate(t["atomic_number"])})
    t, by_sym, by_name, by_z = _table
    rows = []
    for x in ids:
        i = by_z.get(x) if isinstance(x, int) else by_sym.get(x, by_name.get(x))
        if i is None:
            raise ValueError("unknown element identifier: {!r}".format(x))
        rows.append(i)
    if isinstance(columns, str):
        columns = [columns]
    return t.iloc[rows][list(columns)].reset_index(drop=True)
