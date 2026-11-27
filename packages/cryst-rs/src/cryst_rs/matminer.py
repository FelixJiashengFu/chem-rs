"""Alias of ``chem_rs.matminer``."""
import sys

from chem_rs import matminer as _m

sys.modules[__name__] = _m
