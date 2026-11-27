"""Alias of ``chem_rs.jarvis``."""
import sys

from chem_rs import jarvis as _m

sys.modules[__name__] = _m
