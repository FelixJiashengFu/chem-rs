"""Benchmark chem_rs_lgpl.ase.EMT against ASE's EMT (forces after a displacement, as in MD)."""
import time

import numpy as np
from ase.build import bulk
from ase.calculators.emt import EMT as Up

from chem_rs_lgpl.ase import EMT as Rs


def steps(cls, atoms, n=5):
    a = atoms.copy()
    a.calc = cls()
    a.get_forces()  # set-up (neighbour list, parameters) excluded
    rng = np.random.default_rng(0)
    t = time.perf_counter()
    for _ in range(n):
        a.positions += rng.normal(0, 0.01, a.positions.shape)
        a.get_forces()
        a.get_stress()
    return (time.perf_counter() - t) / n


def fmt(t):
    return f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs"


print("| Library | Case | Size | Upstream | chem-rs-lgpl | Speed-up |\n|---|---|---|---:|---:|---:|")
for rep in (3, 8, 16):
    a = bulk("Cu", "fcc", a=3.6, cubic=True).repeat((rep, rep, rep))
    a.rattle(0.05, seed=1)
    tu = min(steps(Up, a) for _ in range(3))
    tr = min(steps(Rs, a) for _ in range(3))
    print(f"| ASE | EMT forces + stress per MD step | {len(a):,} Cu atoms | {fmt(tu)} | {fmt(tr)} | {tu / tr:,.0f}× |")
