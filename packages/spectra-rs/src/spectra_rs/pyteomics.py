"""Alias of ``chem_rs.pyteomics``."""
import sys

from chem_rs import pyteomics as _m

sys.modules[__name__] = _m
