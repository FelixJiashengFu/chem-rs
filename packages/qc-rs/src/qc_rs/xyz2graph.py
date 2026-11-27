"""Alias of ``chem_rs.xyz2graph``."""
import sys

from chem_rs import xyz2graph as _m

sys.modules[__name__] = _m
