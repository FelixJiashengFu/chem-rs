"""Run in the isolated environment described in docs/BENCHMARKS.md."""
from importlib.metadata import version
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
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


def main():
    print(f"{platform.system()} {platform.machine()}, Python {platform.python_version()}. Minimum of 3 rounds.")
    print(f"chem-rs {version('chem-rs')}, xyz2graph {version('xyz2graph')}, NumPy {np.__version__}.")
    print("\n| Case | Size | Upstream | chem-rs | Speed-up |")
    print("|---|---|---:|---:|---:|")
    rng = np.random.default_rng(0)
    with TemporaryDirectory() as directory:
        for n in (1000, 5000, 100000):
            length = (n / 0.1) ** (1 / 3)
            path = Path(directory) / f"{n}.xyz"
            with path.open("w", encoding="utf-8") as xyz_file:
                xyz_file.write(f"{n}\n\n")
                for element, (x, y, z) in zip(rng.choice(["C", "H", "N", "O"], n), rng.uniform(0, length, (n, 3))):
                    xyz_file.write(f"{element} {x:.5f} {y:.5f} {z:.5f}\n")

            def read_xyz():
                MolGraph().read_xyz(path)

            # The dense n x n x 3 float64 displacement array alone needs 24 n^2 bytes.
            upstream = tmin(read_xyz) if n <= 5000 else None
            rx.install()
            try:
                rust = tmin(read_xyz)
            finally:
                rx.uninstall()
            upstream_text = (f"{upstream * 1e3:.3g} ms" if upstream is not None
                             else f"Untimed ({24 * n * n / 1e9:,.0f} GB estimated array)")
            speedup = f"{upstream / rust:,.0f}×" if upstream is not None else "–"
            print(f"| MolGraph().read_xyz | {n:,} atoms | {upstream_text} | {rust * 1e3:.3g} ms | {speedup} |")


if __name__ == "__main__":
    main()
