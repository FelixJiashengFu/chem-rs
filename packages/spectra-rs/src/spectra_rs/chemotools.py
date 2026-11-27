"""Alias of ``chem_rs.chemotools``."""
import sys

from chem_rs import chemotools as _m

sys.modules[__name__] = _m
