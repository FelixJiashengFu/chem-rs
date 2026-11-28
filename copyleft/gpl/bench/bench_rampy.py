"""Benchmark chem_rs_gpl.rampy against RamPy 0.6."""
import os
import sys
import time
import warnings

import numpy as np
import rampy  # noqa: F401

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tests"))
from test_rampy import spec  # noqa: E402

from chem_rs_gpl import rampy as rr  # noqa: E402

bl, fl = sys.modules["rampy.baseline"], sys.modules["rampy.filters"]
warnings.filterwarnings("ignore")


def tmin(f, r=3):
    b = 9e9
    for _ in range(r):
        t = time.perf_counter()
        f()
        b = min(b, time.perf_counter() - t)
    return b


def fmt(t):
    return f"{t:.2f} s" if t >= 1 else f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs"


print("| Library | Case | Size | Upstream | chem-rs-gpl | Speed-up |\n|---|---|---|---:|---:|---:|")
for n in (2000, 5000):
    _, y = spec(n, n)
    for name, up, rs in [
        ("als_baseline(lam=1e5, p=0.01, niter=10)", lambda: bl.als_baseline(y, 1e5, 0.01, 10), lambda: rr.als_baseline(y, 1e5, 0.01, 10)),
        ("arPLS_baseline(lam=1e5, ratio=0.01)", lambda: bl.arPLS_baseline(y, 1e5, 0.01), lambda: rr.arPLS_baseline(y, 1e5, 0.01)),
        ("drPLS_baseline(niter=100, lam=1e5)", lambda: bl.drPLS_baseline(y, 100, 1e5, 0.5, 0.001), lambda: rr.drPLS_baseline(y, 100, 1e5, 0.5, 0.001)),
        ("whittaker(Lambda=1e5)", lambda: fl.whittaker(y), lambda: rr.whittaker(y)),
    ]:
        tu, tr = tmin(up), tmin(rs)
        print(f"| RamPy | {name} | {n:,} points | {fmt(tu)} | {fmt(tr)} | {tu / tr:,.0f}× |")
