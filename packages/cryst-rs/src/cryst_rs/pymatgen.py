"""Alias of ``chem_rs.pymatgen``."""
import sys

from chem_rs import pymatgen as _m

sys.modules[__name__] = _m
