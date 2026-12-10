"""Faster radial distribution functions for matminer (tested with 0.10).

``RadialDistributionFunction`` and ``PartialRadialDistributionFunction``
call ``Structure.get_all_neighbors``, which builds one Python
``PeriodicNeighbor`` object per pair (300,000 of them for a 216-atom cell
at the default 20 Å cut-off) only to read back their distances. pymatgen's
compiled ``get_neighbor_list``, which ``get_all_neighbors`` calls first,
already has those distances; the histograms are built from them directly,
so the features are identical. No Rust is needed for this.

* ``RadialDistributionFunction``, ``PartialRadialDistributionFunction`` —
  subclasses with the fast path.
* ``install()`` / ``uninstall()`` — patch the matminer classes.
"""
import math
from copy import copy

import numpy as np
from matminer.featurizers.structure import rdf as _rdf
from pymatgen.core.periodic_table import Element

__all__ = ["RadialDistributionFunction", "PartialRadialDistributionFunction", "install", "uninstall"]

_RDF, _PRDF = _rdf.RadialDistributionFunction, _rdf.PartialRadialDistributionFunction
_up = {"featurize": _RDF.__dict__["featurize"], "compute_prdf": _PRDF.__dict__["compute_prdf"]}


def featurize(self, s):
    """Drop-in ``RadialDistributionFunction.featurize``."""
    if not s.is_ordered:
        raise ValueError("Disordered structure support not built yet")
    if len(s) == 0:
        return _up["featurize"](self, s)
    all_distances = s.get_neighbor_list(self.cutoff, sites=s.sites)[3]
    dist_hist, dist_bins = np.histogram(all_distances, bins=np.arange(0, self.cutoff + self.bin_size, self.bin_size),
                                        density=False)
    shell_vol = 4.0 / 3.0 * math.pi * (np.power(dist_bins[1:], 3) - np.power(dist_bins[:-1], 3))
    number_density = s.num_sites / s.volume
    return dist_hist / shell_vol / number_density


def compute_prdf(self, s):
    """Drop-in ``PartialRadialDistributionFunction.compute_prdf``."""
    s = copy(s)
    s.remove_oxidation_states()
    if len(s) == 0:
        return _up["compute_prdf"](self, s)
    fractional = s.composition.fractional_composition
    as_reduced_dict = getattr(fractional, "as_reduced_dict", None)
    composition = as_reduced_dict() if as_reduced_dict is not None else fractional.to_reduced_dict
    centers, points, _, dist = s.get_neighbor_list(self.cutoff, sites=s.sites)

    def get_symbol(site):
        return site.specie.symbol if isinstance(site.specie, Element) else site.specie.element.symbol

    sym = np.array([get_symbol(site) for site in s.sites], dtype=object)
    keys = list(composition)
    if not set(sym.tolist()) <= set(keys):
        return _up["compute_prdf"](self, s)
    code = {k: i for i, k in enumerate(keys)}
    sc = np.array([code[x] for x in sym], dtype=np.int64)
    ci, pi = sc[centers], sc[points]
    prdf = {}
    dist_bins = self._make_bins()
    shell_volume = 4.0 / 3.0 * math.pi * (np.power(dist_bins[1:], 3) - np.power(dist_bins[:-1], 3))
    for a in keys:
        for b in keys:
            sel = dist[(ci == code[a]) & (pi == code[b])]
            dist_hist, dist_bins = np.histogram(sel, bins=dist_bins, density=False)
            n_alpha = composition[a] * s.num_sites
            prdf[(a, b)] = dist_hist / shell_volume / n_alpha
    return dist_bins[:-1], prdf


class RadialDistributionFunction(_RDF):
    __doc__ = _RDF.__doc__
    featurize = featurize


class PartialRadialDistributionFunction(_PRDF):
    __doc__ = _PRDF.__doc__
    compute_prdf = compute_prdf


def install():
    _RDF.featurize = featurize
    _PRDF.compute_prdf = compute_prdf


def uninstall():
    _RDF.featurize = _up["featurize"]
    _PRDF.compute_prdf = _up["compute_prdf"]
