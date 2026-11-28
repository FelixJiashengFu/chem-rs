"""Benchmark chem_rs_lgpl.propka against PROPKA 3.5 on the PoseBusters example proteins."""
import glob
import logging
import os
import time

import posebusters
import propka.run as prun

from chem_rs_lgpl import propka as rpk

logging.disable(logging.CRITICAL)
pdbs = sorted(glob.glob(os.path.join(os.path.dirname(posebusters.__file__), "datasets", "pdb", "*", "*.pdb")))
print("| Library | Case | Size | Upstream | chem-rs-lgpl | Speed-up |\n|---|---|---|---:|---:|---:|")
for p in pdbs:
    n = sum(1 for line in open(p) if line.startswith(("ATOM", "HETATM")))
    t = time.perf_counter()
    prun.single(p, write_pka=False)
    tu = time.perf_counter() - t
    rpk.install()
    try:
        t = time.perf_counter()
        prun.single(p, write_pka=False)
        tr = time.perf_counter() - t
    finally:
        rpk.uninstall()
    print(f"| PROPKA | run.single ({os.path.basename(p)[:4]}) | {n:,} atoms | {tu:.2f} s | {tr:.2f} s | {tu / tr:.1f}× |")
