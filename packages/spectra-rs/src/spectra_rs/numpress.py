"""Alias of ``chem_rs.numpress``."""
import sys

from chem_rs import numpress as _m

sys.modules[__name__] = _m
