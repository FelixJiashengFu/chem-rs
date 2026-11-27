"""xyz2graph needs its own environment (it pins an older networkx); run there:
python bench/bench_xyz2graph.py"""
import os
import tempfile
import time

import numpy as np
from xyz2graph import MolGraph

from chem_rs import xyz2graph as rx


def tmin(f, rounds=3):
    best = float("inf")
    for _ in range(rounds):
        t = time.perf_counter()
        f()
        best = min(best, time.perf_counter() - t)
    return best


rng = np.random.default_rng(0)
d = tempfile.mkdtemp()
for n in (1000, 5000, 100000):
    L = (n / 0.1) ** (1 / 3)
    p = os.path.join(d, f"{n}.xyz")
    with open(p, "w") as fh:
        fh.write(f"{n}\n\n" + "".join(f"{e} {a:.5f} {b:.5f} {c:.5f}\n" for e, (a, b, c) in
                                      zip(rng.choice(["C", "H", "N", "O"], n), rng.uniform(0, L, (n, 3)))))
    # upstream's dense n x n x 3 difference array needs 24 n^2 bytes (9.6 GB at 20,000 atoms)
    up = tmin(lambda: MolGraph().read_xyz(p)) if n <= 5000 else None
    rx.install()
    rs = tmin(lambda: MolGraph().read_xyz(p))
    rx.uninstall()
    ups = f"{up * 1e3:.3g} ms" if up else f"needs {24 * n * n / 1e9:,.0f} GB"
    sp = f"{up / rs:,.0f}×" if up else "–"
    print(f"| xyz2graph | MolGraph().read_xyz | {n:,} atoms | {ups} | {rs * 1e3:.3g} ms | – | {sp} | – |")
