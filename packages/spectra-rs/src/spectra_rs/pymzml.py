"""Alias of ``chem_rs.pymzml``."""
import sys

from chem_rs import pymzml as _m

sys.modules[__name__] = _m
