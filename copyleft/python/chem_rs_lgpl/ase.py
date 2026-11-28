"""ASE's EMT calculator with the neighbour search and both passes in Rust.

``EMT`` is a drop-in for ``ase.calculators.emt.EMT``: same parameters, same
properties (energy, energies, forces, stress), same results to round-off.
NumPy's vectorised ``exp``/``log`` and ASE's summation order are not
reproduced bit for bit; values agree to about 1e-13 relative.
Cells the Rust neighbour search does not handle (a periodic direction with a
degenerate cell) fall back to ASE.
"""
import numpy as np
from ase.calculators import emt as _emt
from ase.calculators.calculator import Calculator, PropertyNotImplementedError, all_changes

from ._core import ase as _rs

__all__ = ["EMT", "install", "uninstall"]

_Up = _emt.EMT
_KEYS = ("E0", "s0", "V0", "eta2", "kappa", "lambda", "inv12gamma1", "neghalfv0overgamma2")


class EMT(_Up):
    __doc__ = _Up.__doc__

    def calculate(self, atoms=None, properties=['energy'], system_changes=all_changes):  # noqa: B006
        Calculator.calculate(self, atoms, properties, system_changes)
        if "numbers" in system_changes:
            self.initialize(self.atoms)
        a = self.atoms
        par = np.array([self.par[k] for k in _KEYS], dtype=float)
        out = _rs.emt(np.ascontiguousarray(a.positions, dtype=float), np.ascontiguousarray(a.cell[:], dtype=float),
                      tuple(bool(x) for x in a.pbc), [int(z) for z in self.ia2iz], par,
                      np.ascontiguousarray(self.chi, dtype=float), float(self.rc), float(self.rc_list), float(self.acut))
        if out is None:
            return _Up.calculate(self, atoms, properties, system_changes)
        energies, forces, stress = out
        self.energies[:] = energies
        self.forces[:] = forces
        self.stress[:] = stress
        self.deds[:] = 0.0
        self.energies -= self.par["E0"][self.ia2iz]
        energy = np.add.reduce(self.energies, axis=0)
        self.results["energy"] = self.results["free_energy"] = energy
        self.results["energies"] = self.energies
        self.results["forces"] = self.forces
        if self.atoms.cell.rank == 3:
            self.stress = (self.stress + self.stress.T) * 0.5
            self.stress /= self.atoms.get_volume()
            self.results["stress"] = self.stress.flat[[0, 4, 8, 5, 2, 1]]
        elif "stress" in properties:
            raise PropertyNotImplementedError


def install():
    _emt.EMT = EMT
    import ase.calculators.emt
    ase.calculators.emt.EMT = EMT


def uninstall():
    _emt.EMT = _Up
