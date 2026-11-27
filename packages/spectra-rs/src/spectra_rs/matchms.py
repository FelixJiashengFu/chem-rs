"""Alias of ``chem_rs.matchms``."""
import sys

from chem_rs import matchms as _m

sys.modules[__name__] = _m
