"""Alias of ``chem_rs.nmrsim``."""
import sys

from chem_rs import nmrsim as _m

sys.modules[__name__] = _m
