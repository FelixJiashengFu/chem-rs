"""Benchmarks: upstream library vs chem-rs on the same inputs.

Run from the repo root with ``python bench/run_benchmarks.py``. The results
are printed to stdout, or saved as well when ``--output`` is supplied.
"""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import platform
import random
import sys
import time

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--rounds", type=int, default=3, help="Measurements per implementation (default: 3).")
parser.add_argument("--output", type=Path, help="Optional Markdown report path.")
args = parser.parse_args()
if args.rounds < 1:
    parser.error("--rounds must be positive")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tests"))
from conftest import rdkit_corpus  # noqa: E402


def fmt(t):
    return f"{t:.2f} s" if t >= 1 else f"{t * 1e3:.3g} ms" if t >= 1e-3 else f"{t * 1e6:.3g} µs"


def accepted_by_upstream(func, inputs):
    accepted = []
    for item in inputs:
        try:
            func(item)
        except ValueError:
            continue
        accepted.append(item)
    if not accepted:
        raise ValueError(f"{func!r} accepted no benchmark inputs")
    return accepted


rows = []


def case(lib, what, size, up, rs, batch=None):
    implementations = (up, rs) if batch is None else (up, rs, batch)
    best = [float("inf")] * len(implementations)
    print(f"Timing {lib}: {what} ({size})", file=sys.stderr, flush=True)
    for round_index in range(args.rounds):
        for position in range(len(implementations)):
            index = (round_index + position) % len(implementations)
            start = time.perf_counter()
            implementations[index]()
            best[index] = min(best[index], time.perf_counter() - start)
    tu, tr, *batch_time = best
    rows.append((lib, what, size, tu, tr, batch_time[0] if batch_time else None))


corpus = rdkit_corpus(n_random=0)
rnd = random.Random(1)
smi = rnd.sample(corpus, 2000)

# SELFIES
import selfies as sf  # noqa: E402
from chem_rs import selfies as rsf  # noqa: E402
enc = []
for s in smi:
    try:
        enc.append((s, sf.encoder(s)))
    except sf.EncoderError:
        continue
S, E = [a for a, _ in enc][:1000], [b for _, b in enc][:1000]
if not S:
    raise ValueError("SELFIES accepted no benchmark SMILES")
case("selfies", "encoder", f"{len(S):,} SMILES", lambda: [sf.encoder(s) for s in S], lambda: [rsf.encoder(s) for s in S],
     lambda: rsf.encoder_batch(S))
case("selfies", "decoder", f"{len(E):,} SELFIES", lambda: [sf.decoder(s) for s in E], lambda: [rsf.decoder(s) for s in E],
     lambda: rsf.decoder_batch(E))

# formulas for the formula libraries
from rdkit import Chem  # noqa: E402
from rdkit.Chem.rdMolDescriptors import CalcMolFormula  # noqa: E402
forms = []
for s in smi[:1000]:
    m = Chem.MolFromSmiles(s)
    if m is not None:
        f = CalcMolFormula(m)
        if f.isalnum():
            forms.append(f)

import molmass  # noqa: E402
from chem_rs import molmass as rmm  # noqa: E402
case("molmass", "Formula(f).mass", f"{len(forms)} formulas", lambda: [molmass.Formula(f).mass for f in forms],
     lambda: [rmm.Formula(f).mass for f in forms], lambda: rmm.batch_mass(forms))
case("molmass", "isotope spectrum C100H202", "1 formula", lambda: molmass.Formula("C100H202").spectrum(),
     lambda: rmm.Formula("C100H202").spectrum())

import periodictable  # noqa: E402
from chem_rs import periodictable as rpt  # noqa: E402
case("periodictable", "formula(f)", f"{len(forms)} formulas", lambda: [periodictable.formula(f) for f in forms],
     lambda: [rpt.formula(f) for f in forms])

import chemformula  # noqa: E402
from chem_rs import chemformula as rcf  # noqa: E402
case("chemformula", "ChemFormula(f).formula_weight", f"{len(forms)} formulas",
     lambda: [chemformula.ChemFormula(f).formula_weight for f in forms],
     lambda: [rcf.ChemFormula(f).formula_weight for f in forms])

import pyvalem.formula as pvf  # noqa: E402
from chem_rs import pyvalem as rpv  # noqa: E402
case("PyValem", "Formula(f)", f"{len(forms)} formulas", lambda: [pvf.Formula(f) for f in forms],
     lambda: [rpv.Formula(f) for f in forms], lambda: rpv.parse_batch(forms))

from chemlib import chemistry as chl  # noqa: E402
from chem_rs import chemlib as rcl  # noqa: E402
f50 = forms[:50]
case("chemlib", "Compound(f).molar_mass()", "50 formulas", lambda: [chl.Compound(f).molar_mass() for f in f50],
     lambda: [rcl.Compound(f).molar_mass() for f in f50], lambda: rcl.batch_molar_mass(f50))

import mendeleev  # noqa: E402
from chem_rs import mendeleev as rmd  # noqa: E402
els = ["C", "H", "O", "N", "S"]
rmd.element(els)  # warm the cache once (the first call costs as much as upstream)
case("mendeleev", "element(sym), repeated", "5 elements", lambda: [mendeleev.element(e) for e in els],
     lambda: [rmd.element(e) for e in els])

import pint  # noqa: E402
from chem_rs import pint as rpi  # noqa: E402
u = pint.get_application_registry()
xs = [rnd.uniform(0, 100) for _ in range(10000)]
conv = rpi.converter("kJ/mol", "kcal/mol")
case("Pint", "scalar kJ/mol → kcal/mol", "10,000 values", lambda: [u.Quantity(x, "kJ/mol").to("kcal/mol").m for x in xs],
     lambda: [conv(x) for x in xs])

import pysmiles  # noqa: E402
from chem_rs import pysmiles as rps  # noqa: E402
P = accepted_by_upstream(pysmiles.read_smiles, smi[:500])
case("PySMILES", "read_smiles", f"{len(P):,} SMILES", lambda: [pysmiles.read_smiles(s) for s in P],
     lambda: [rps.read_smiles(s) for s in P])

# ---------------------------------------------------------------- batch 2
import numpy as np  # noqa: E402

import matchms.similarity as mms  # noqa: E402
from chem_rs import matchms as rmm  # noqa: E402
from test_matchms import spectra as ms_spectra  # noqa: E402
S = ms_spectra(5, 300)
up_cg, rs_cg = mms.CosineGreedy(), rmm.CosineGreedy()
case("matchms", "CosineGreedy all-vs-all", "300 × 300 spectra", lambda: up_cg.matrix(S, S, progress_bar=False),
     lambda: rs_cg.matrix(S, S, progress_bar=False))
up_mc, rs_mc = mms.ModifiedCosineGreedy(), rmm.ModifiedCosineGreedy()
case("matchms", "ModifiedCosineGreedy all-vs-all", "300 × 300 spectra",
     lambda: up_mc.matrix(S, S, progress_bar=False), lambda: rs_mc.matrix(S, S, progress_bar=False))

from nmrsim.qm import qm_spinsystem as nmr_up  # noqa: E402
from chem_rs import nmrsim as rnmr  # noqa: E402
nrng = np.random.default_rng(3)
for nsp in (6, 8):
    v = nrng.uniform(50, 1200, nsp)
    J = nrng.uniform(-20, 20, (nsp, nsp))
    J = (J + J.T) / 2
    np.fill_diagonal(J, 0)
    case("nmrsim", "qm_spinsystem (dense)", f"{nsp} spins", lambda: nmr_up(v, J, sparse=False),
         lambda: rnmr.qm_spinsystem(v, J, sparse=False))

from pyteomics import achrom, electrochem, parser as pparser  # noqa: E402
from pyteomics.mass import mass as pmass  # noqa: E402
from chem_rs import pyteomics as rpt  # noqa: E402
prnd = random.Random(0)
peps = []
for _ in range(40):
    prot = "".join(prnd.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(500))
    peps += sorted(pparser.cleave(prot, "trypsin", 2))
peps = peps[:4000]
case("Pyteomics", "calculate_mass(sequence=p)", "4,000 peptides", lambda: [pmass.calculate_mass(sequence=p) for p in peps],
     lambda: [rpt.calculate_mass(sequence=p) for p in peps], lambda: rpt.calculate_mass_batch(peps))
case("Pyteomics", "calculate_mass(sequence=p, charge=2)", "4,000 peptides",
     lambda: [pmass.calculate_mass(sequence=p, charge=2) for p in peps],
     lambda: [rpt.calculate_mass(sequence=p, charge=2) for p in peps], lambda: rpt.calculate_mass_batch(peps, charge=2))
case("Pyteomics", "fast_mass2(p)", "4,000 peptides", lambda: [pmass.fast_mass2(p) for p in peps],
     lambda: [rpt.fast_mass2(p) for p in peps], lambda: rpt.fast_mass2_batch(peps))
case("Pyteomics", "electrochem.pI(p)", "4,000 peptides", lambda: [electrochem.pI(p) for p in peps],
     lambda: [rpt.pI(p) for p in peps], lambda: rpt.pI_batch(peps))
case("Pyteomics", "achrom.calculate_RT(p)", "4,000 peptides",
     lambda: [achrom.calculate_RT(p, achrom.RCs_guo_ph7_0) for p in peps],
     lambda: [rpt.calculate_RT(p, achrom.RCs_guo_ph7_0) for p in peps],
     lambda: rpt.calculate_RT_batch(peps, achrom.RCs_guo_ph7_0))
case("Pyteomics", "fragment_series(p)", "500 peptides", lambda: [pmass.fragment_series(p) for p in peps[:500]],
     lambda: [rpt.fragment_series(p) for p in peps[:500]])

from chemotools import baseline as ctb  # noqa: E402
from chem_rs import chemotools as rct  # noqa: E402
from test_chemotools import spectra as ct_spectra  # noqa: E402
X = ct_spectra(0, n=200, m=1000)
for nm_ in ("AsLs", "AirPls", "ArPls"):
    eu, er = getattr(ctb, nm_)().fit(X), getattr(rct, nm_)().fit(X)
    case("chemotools", f"{nm_}().transform", "200 × 1,000 spectra", lambda: eu.transform(X), lambda: er.transform(X))

from impedance.models.circuits import fitting as ifit  # noqa: E402
from chem_rs import impedance as rimp  # noqa: E402
F = np.logspace(5, -2, 70)
circ = "R0-p(R1-Wo1,CPE1)-L0"
p0 = [0.01, 0.02, 0.1, 200.0, 1e-3, 0.9, 1e-7]
Zw = ifit.wrapCircuit(circ, {})(F, *p0)
Zc = (Zw[:70] + 1j * Zw[70:]) * (1 + 0.01 * np.random.default_rng(0).standard_normal(70))
g0 = [0.012, 0.025, 0.09, 150, 1.2e-3, 0.85, 1.1e-7]
case("impedance.py", "circuit_fit, R-p(R-Wo,CPE)-L", "70 frequencies", lambda: ifit.circuit_fit(F, Zc, circ, g0),
     lambda: rimp.circuit_fit(F, Zc, circ, g0))
Pset = np.array(p0) * np.random.default_rng(1).uniform(0.8, 1.2, (2000, 7))
case("impedance.py", "evaluate parameter sets", "2,000 sets × 70 freq",
     lambda: [ifit.wrapCircuit(circ, {})(F, *row) for row in Pset],
     lambda: [rimp.wrapCircuit(circ, {})(F, *row) for row in Pset], lambda: rimp.simulate(circ, Pset, F))

from pymzml.ms_numpress import MSNumpress  # noqa: E402
from chem_rs import numpress as rnp  # noqa: E402
mzv = np.cumsum(np.random.default_rng(0).uniform(0.001, 0.5, 5000)) + 100
encl = rnp.encode_linear(mzv)
_m = MSNumpress()


def _pydec():
    _m.encoded_data = bytearray(encl.tobytes())
    _m.decode_linear()


case("pymzML", "MS-Numpress linear decode", "5,000 values", _pydec, lambda: rnp.decode_linear(encl))


import rdkit.Chem  # noqa: E402,F401  (before morfeus: openbabel first crashes RDKit)
import morfeus as _mf  # noqa: E402
from chem_rs import morfeus as rmf  # noqa: E402
from test_morfeus import CPX  # noqa: E402
case("MORFEUS", "SASA(elements, coords)", f"{len(CPX)} ligands + Pd", lambda: [_mf.SASA(e, c) for e, c in CPX],
     lambda: [rmf.SASA(e, c) for e, c in CPX])
case("MORFEUS", "BuriedVolume(..., 1)", f"{len(CPX)} ligands + Pd", lambda: [_mf.BuriedVolume(e, c, 1) for e, c in CPX],
     lambda: [rmf.BuriedVolume(e, c, 1) for e, c in CPX])


def _cone(cls, item):
    return cls(*item, 1, method="internal").cone_angle


_cone_inputs = accepted_by_upstream(lambda item: _cone(_mf.ConeAngle, item), CPX)
case("MORFEUS", "ConeAngle(..., method='internal')", f"{len(_cone_inputs)} ligands + Pd",
     lambda: [_cone(_mf.ConeAngle, item) for item in _cone_inputs],
     lambda: [_cone(rmf.ConeAngle, item) for item in _cone_inputs])
case("MORFEUS", "ConeAngle, P(tBu)3", "1 ligand", lambda: _mf.ConeAngle(*CPX[2], 1, method="internal"),
     lambda: rmf.ConeAngle(*CPX[2], 1, method="internal"))


def _solid(cls, item):
    return cls(*item, 1).solid_angle


_solid_inputs = accepted_by_upstream(lambda item: _solid(_mf.SolidAngle, item), CPX)
case("MORFEUS", "SolidAngle(..., 1)", f"{len(_solid_inputs)} ligands + Pd",
     lambda: [_solid(_mf.SolidAngle, item) for item in _solid_inputs],
     lambda: [_solid(rmf.SolidAngle, item) for item in _solid_inputs])


import warnings as _w  # noqa: E402
_w.filterwarnings("ignore")
from pymatgen.core import Lattice as _Lat, Structure as _St  # noqa: E402
from pymatgen.analysis.diffraction.xrd import XRDCalculator  # noqa: E402
from chem_rs import pymatgen as rpmg, matminer as rmm, jarvis as rjv  # noqa: E402
from matminer.featurizers.structure import rdf as _mrdf  # noqa: E402
from jarvis.core.atoms import Atoms as _JA  # noqa: E402
from jarvis.analysis.structure.neighbors import NeighborsAnalysis as _JNA  # noqa: E402
nacl = _St.from_spacegroup("Fm-3m", _Lat.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [.5, .5, .5]])
nacl216 = nacl * (3, 3, 3)


def _xrd_rs():
    rpmg.install()
    try:
        XRDCalculator().get_pattern(nacl216)
    finally:
        rpmg.uninstall()


case("pymatgen", "XRDCalculator().get_pattern", "216 atoms", lambda: XRDCalculator().get_pattern(nacl216), _xrd_rs)
case("matminer", "RadialDistributionFunction", "216 atoms, 20 Å", lambda: _mrdf.RadialDistributionFunction().featurize(nacl216),
     lambda: rmm.RadialDistributionFunction().featurize(nacl216))
_pu = _mrdf.PartialRadialDistributionFunction().fit([nacl216])
_pr = rmm.PartialRadialDistributionFunction().fit([nacl216])
case("matminer", "PartialRadialDistributionFunction", "216 atoms, 20 Å", lambda: _pu.featurize(nacl216),
     lambda: _pr.featurize(nacl216))
for _cell, _lab in ((nacl, "8 atoms"), (nacl * (2, 2, 1), "32 atoms")):
    _ja = _JA(lattice_mat=_cell.lattice.matrix, coords=_cell.frac_coords, elements=[str(x.specie) for x in _cell],
              cartesian=False)
    case("JARVIS-Tools", "NeighborsAnalysis.get_all_distributions", _lab,
         lambda: _JNA(_ja).get_all_distributions, lambda: rjv.NeighborsAnalysis(_ja).get_all_distributions)

import logging as _lg  # noqa: E402
_lg.getLogger("pymbar").setLevel(_lg.ERROR)
from pymbar import timeseries as _ts  # noqa: E402
from chem_rs import pymbar as rpmb  # noqa: E402
_x20k = np.random.default_rng(0).standard_normal(20000)
_walk = np.cumsum(np.random.default_rng(0).standard_normal(100000))
case("pymbar", "timeseries.detect_equilibration", "20,000 samples", lambda: _ts.detect_equilibration(_x20k),
     lambda: rpmb.detect_equilibration(_x20k))
case("pymbar", "timeseries.subsample_correlated_data", "100,000-step random walk",
     lambda: _ts.subsample_correlated_data(_walk), lambda: rpmb.subsample_correlated_data(_walk))
import MDAnalysis as _mda  # noqa: E402
import prolif as _plf  # noqa: E402
from chem_rs import prolif as rplf  # noqa: E402
_u = _mda.Universe(_plf.datafiles.TOP, _plf.datafiles.TRAJ)
_lig = _u.select_atoms("resname LIG")
_prot = _u.select_atoms("protein and byres around 6.0 group ligand", ligand=_lig)


def _plf_run():
    _plf.Fingerprint().run(_u.trajectory[:20], _lig, _prot, n_jobs=1, progress=False)


def _plf_rs():
    rplf.install()
    try:
        _plf_run()
    finally:
        rplf.uninstall()


case("ProLIF", "Fingerprint().run (default interactions)", f"20 frames, {_prot.n_atoms:,} protein atoms", _plf_run, _plf_rs)

ncpu = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
thread_settings = ("RAYON_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS")
threads = ", ".join(f"{key}={os.environ.get(key, '<unset>')}" for key in thread_settings)
distributions = (
    "chem-rs", "numpy", "scipy", "rdkit", "selfies", "molmass", "periodictable", "chemformula",
    "pyvalem", "chemlib", "mendeleev", "pint", "networkx", "pysmiles", "matchms", "nmrsim", "pyteomics",
    "chemotools", "impedance", "pymzml", "morfeus-ml", "pymatgen", "matminer", "jarvis-tools", "pymbar",
    "MDAnalysis", "prolif",
)
versions = ", ".join(f"{name} {version(name)}" for name in distributions)
out = ["# chem-rs benchmark results", "",
       f"{platform.system()} {platform.machine()}, Python {platform.python_version()}, {ncpu} available logical CPUs.",
       f"Minimum of {args.rounds} measurement(s) per implementation, with rotating order within each case.", "",
       f"Thread settings: {threads}.", "", f"Packages: {versions}.", "",
       "| Library | Case | Size | Upstream | chem-rs | chem-rs batch | Upstream / chem-rs | Upstream / batch |",
       "|---|---|---|---:|---:|---:|---:|---:|"]
for lib, what, size, tu, tr, tb in rows:
    out.append(f"| {lib} | {what} | {size} | {fmt(tu)} | {fmt(tr)} | {fmt(tb) if tb else '–'} | "
               f"{tu / tr:,.3g}× | {f'{tu / tb:,.3g}×' if tb else '–'} |")
report = "\n".join(out) + "\n"
if args.output is not None:
    args.output.write_text(report, encoding="utf-8")
print(report, end="")
