"""Alias of ``chem_rs.morfeus``."""
import sys

from chem_rs import morfeus as _m

sys.modules[__name__] = _m
