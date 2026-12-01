# chem-rs

**Rust acceleration for the Python chemistry stack: formulas, SMILES/SELFIES, mass spectrometry, NMR and spectroscopy, electrochemistry, quantum-chemistry tooling, materials, biomolecules and free energy, and LLM synthesis planning (MSP-LLM).**<br>
**为 Python 化学生态提供 Rust 加速：化学式、SMILES/SELFIES、质谱、核磁与光谱、电化学、量化工具、材料、生物大分子与自由能，以及大模型合成路线规划（MSP-LLM）。**

[English](#english) · [中文](#中文)

Companion to [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) (thermodynamics and kinetics).
Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**; see [CONTRIBUTORS.md](CONTRIBUTORS.md).

---

## English

chem-rs ports the hot paths of open-source Python chemistry libraries to Rust and exposes them back to Python through PyO3.
Each `chem_rs.<library>` module is a **drop-in**: same names, same arguments, and the same results as the upstream
library, down to value types, dictionary key order and exception messages. Where a library's behaviour depends on
CPython or networkx internals (set iteration order, dict order, matching tie-breaks), those internals are replicated,
not approximated. Anything the Rust path does not cover is passed to the upstream library, so callers never see a
difference except the speed.

### Libraries at a glance

The catalogue behind this project lists 198 Python chemistry libraries. 16 thermodynamics and kinetics libraries are
covered by [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) and 8 others already ship Rust. Of the
remaining 174, triage put 117 aside because their time is already spent in compiled code (43), in a wrapped
compiled library (22), on the GPU (22) or in the network, a scheduler or a browser (30). The other **57** (Tier A)
were each installed and profiled here. 26 of them are now covered by a drop-in (20 in Rust, three of those in the separate
copyleft packages `chem-rs-lgpl` and `chem-rs-gpl`; 5 with a pure-Python fast path or cache that gives the same results;
alchemlyb through `chem_rs.pymbar.install()`); the other 31 were measured and documented with
the reason they are left alone. Every library, with its tier, is in [docs/LIBRARIES.md](docs/LIBRARIES.md).

<!-- libraries:en:begin -->
| Library | What it does | chem-rs | Module | Speed-up | Notes |
|---|---|---|---|---:|---|
| [ASE](https://pypi.org/project/ase/) | Atomic Simulation Environment: build, run and analyze atomistic calculations with many codes. | Rust port | `chem_rs_lgpl.ase` | 7–13× | LGPL, in chem-rs-lgpl: the EMT calculator; `neighbor_list` is already C |
| [chemformula](https://pypi.org/project/chemformula/) | Parses and formats chemical formulas (LaTeX, HTML). | Rust port | `chem_rs.chemformula` | 93× | parser and element counts |
| [chemlib](https://pypi.org/project/chemlib/) | Educational chemistry: stoichiometry, balancing, electrochemistry. | Rust port | `chem_rs.chemlib` | 155× (batch 2,894×) | Rust parser; most of the gain is reading the element table once |
| [chemotools](https://pypi.org/project/chemotools/) | Spectral preprocessing for chemometrics, scikit-learn style. | Rust port | `chem_rs.chemotools` | 7–8× | AsLS / AirPLS / ArPLS baselines |
| [impedance.py](https://pypi.org/project/impedance/) | Electrochemical impedance spectroscopy fitting. | Rust port | `chem_rs.impedance` | 6× fit, 147× sweeps | circuit evaluation and `simulate()` |
| [JARVIS-Tools](https://pypi.org/project/jarvis-tools/) | NIST JARVIS toolkit for materials data and simulations. | Rust port | `chem_rs.jarvis` | 97–190× | CFID `NeighborsAnalysis` |
| [matchms](https://pypi.org/project/matchms/) | Import, clean and compare mass spectra. | Rust port | `chem_rs.matchms` | 129–201× | cosine / modified cosine, all-vs-all |
| [molmass](https://pypi.org/project/molmass/) | Molecular mass, elemental composition and mass distribution. | Rust port | `chem_rs.molmass` | 6–31× (batch 20×) | parser, masses, isotope spectrum |
| [MORFEUS](https://pypi.org/project/morfeus-ml/) | Steric and electronic descriptors (buried volume, Sterimol, cone angle...). | Rust port | `chem_rs.morfeus` | 4–5×; cone angle 52–80× | SASA, buried volume, cone angle, solid angle |
| [nmrsim](https://pypi.org/project/nmrsim/) | Simulates NMR spectra from chemical shifts and couplings. | Rust port | `chem_rs.nmrsim` | 15–296× | second-order spin simulation |
| [periodictable](https://pypi.org/project/periodictable/) | Periodic table with masses, isotopes, X-ray/neutron data. | Rust port | `chem_rs.periodictable` | 38× | compound formula grammar |
| [PROPKA](https://pypi.org/project/propka/) | Predicts pKa values of ionizable groups in proteins. | Rust port | `chem_rs_lgpl.propka` | 2–4× | LGPL, in chem-rs-lgpl: desolvation and backbone search, identical pKa |
| [pymbar](https://pypi.org/project/pymbar/) | MBAR/BAR estimators for free energies. | Rust port | `chem_rs.pymbar` | 8–11× | timeseries: inefficiency, equilibration, decorrelation |
| [pymzML](https://pypi.org/project/pymzml/) | Fast parsing of mzML mass-spec files. | Rust port | `chem_rs.pymzml`, `chem_rs.numpress` | 169× | MS-Numpress codec (also fixes reading without Cython) |
| [PySMILES](https://pypi.org/project/pysmiles/) | Lightweight SMILES reader/writer producing NetworkX graphs. | Rust port | `chem_rs.pysmiles` | 6× | aromaticity: networkx matching and cycles |
| [Pyteomics](https://pypi.org/project/pyteomics/) | Proteomics/MS data: mass calculation, file parsing. | Rust port | `chem_rs.pyteomics` | 2–14× (batch 31–135×) | peptide masses, pI, retention time, fragments |
| [PyValem](https://pypi.org/project/pyvalem/) | Parses atomic/molecular states and formulas. | Rust port | `chem_rs.pyvalem` | 48× (batch 67×) | formula grammar and attributes |
| [RamPy](https://pypi.org/project/rampy/) | Raman/IR spectra processing (baseline, peak fitting). | Rust port | `chem_rs_gpl.rampy` | 10–2,569× | GPL-2, in chem-rs-gpl: banded solves instead of a dense n×n matrix |
| [SELFIES](https://pypi.org/project/selfies/) | 100% robust string representation of molecules, popular for generative models. | Rust port | `chem_rs.selfies` | 20–27× (batch 66–88×) | encoder and decoder |
| [xyz2graph](https://pypi.org/project/xyz2graph/) | Converts XYZ files to molecular graphs and 3D plots. | Rust port | `chem_rs.xyz2graph` | 6–50× (100k atoms: 0.5 s vs 240 GB) | bond detection with a cell list |
| [matminer](https://pypi.org/project/matminer/) | Data mining and featurization for materials. | Python fast path | `chem_rs.matminer` | 77–82× | RDF / partial RDF featurizers |
| [mendeleev](https://pypi.org/project/mendeleev/) | Rich database of element and isotope properties. | Python fast path | `chem_rs.mendeleev` | per-call cache | per-process cache instead of ~19,000 ORM rows per call |
| [Pint](https://pypi.org/project/pint/) | Physical units and conversions. | Python fast path | `chem_rs.pint` | 1,844× (scalars) | `converter()` reuses Pint's cached factor |
| [ProLIF](https://pypi.org/project/prolif/) | Protein-ligand interaction fingerprints from MD or docking. | Python fast path | `chem_rs.prolif` | 2× | van der Waals contacts |
| [pymatgen](https://pypi.org/project/pymatgen/) | Materials analysis: structures, phase diagrams, electronic structure, I/O for VASP etc. | Python fast path | `chem_rs.pymatgen` | 3× | XRD crystal families; matcher/Ewald/CrystalNN already compiled |
| [alchemlyb](https://pypi.org/project/alchemlyb/) | Standardized alchemical free-energy analysis. | covered | `chem_rs.pymbar` | 8–11× | its equilibration and subsampling, via `chem_rs.pymbar.install()` |
| [Basis Set Exchange](https://pypi.org/project/basis_set_exchange/) | Library and API for Gaussian basis sets in many formats. | profiled, not ported | – | – | ~8 ms per lookup (JSON read) |
| [BEEP](https://pypi.org/project/beep/) | Battery evaluation and early prediction (Toyota Research). | profiled, not ported | – | – | pandas group-bys |
| [BioPandas](https://pypi.org/project/biopandas/) | Loads PDB/MOL2 files into pandas DataFrames. | profiled, not ported | – | – | pandas bound |
| [brukeropus](https://pypi.org/project/brukeropus/) | Reads Bruker OPUS FT-IR files. | profiled, not ported | – | – | file reads already take milliseconds |
| [ccinput](https://pypi.org/project/ccinput/) | Generates input files for computational chemistry packages. | profiled, not ported | – | – | 0.4 ms string templating |
| [cclib](https://pypi.org/project/cclib/) | Parses and interprets output of computational chemistry programs. | profiled, not ported | – | – | ~60 line-by-line parsers, no single hot loop |
| [cellpy](https://pypi.org/project/cellpy/) | Battery cycling data processing. | profiled, not ported | – | – | pandas group-bys |
| [CGRtools](https://pypi.org/project/CGRtools/) | Condensed Graphs of Reaction for reaction representation and processing. | profiled, not ported | – | – | superseded by Chython; does not build |
| [Chython](https://pypi.org/project/chython/) | Cheminformatics library for molecules and reactions (successor of CGRtools). | profiled, not ported | – | – | already Cython-compiled |
| [diffpy.structure](https://pypi.org/project/diffpy.structure/) | Crystal structure container and parsers (DiffPy). | profiled, not ported | – | – | spread over the PyCifRW parser |
| [galvani](https://pypi.org/project/galvani/) | Reads BioLogic and Arbin electrochemistry files. | profiled, not ported | – | – | GPL-3; NumPy structured-dtype reads, already vectorised |
| [geomeTRIC](https://pypi.org/project/geometric/) | Geometry optimizer using translation-rotation internal coordinates. | profiled, not ported | – | – | ~15 ms per step, negligible next to a QM gradient |
| [GoodVibes](https://pypi.org/project/goodvibes/) | Quasi-harmonic thermochemistry corrections from QC output. | profiled, not ported | – | – | ~100 ms per job, mostly parsing and printing |
| [hiPhive](https://pypi.org/project/hiphive/) | Force constants for anharmonic lattice dynamics. | profiled, not ported | – | – | already numba-compiled |
| [IOData](https://pypi.org/project/qc-iodata/) | Reads/writes many quantum chemistry file formats (HORTON ecosystem). | profiled, not ported | – | – | already NumPy-vectorised |
| [lmfit](https://pypi.org/project/lmfit/) | Non-linear least-squares peak/curve fitting widely used for spectra. | profiled, not ported | – | – | time is in SciPy and the user's objective |
| [Mordred](https://pypi.org/project/mordredcommunity/) | Calculator for 1,800+ 2D/3D molecular descriptors (community-maintained fork). | profiled, not ported | – | – | descriptor framework overhead; exact Chi rewrite gave only 1.09× |
| [nmrglue](https://pypi.org/project/nmrglue/) | Reads, writes and processes NMR data (Bruker, Varian, NMRPipe...). | profiled, not ported | – | – | already NumPy-vectorised |
| [pdb-tools](https://pypi.org/project/pdb-tools/) | Swiss-army knife for manipulating PDB files. | profiled, not ported | – | – | streaming line filters, I/O bound |
| [PDB2PQR](https://pypi.org/project/pdb2pqr/) | Prepares structures for electrostatics (protonation, charges). | profiled, not ported | – | – | hundreds of small NumPy calls, no hot loop |
| [PLIP](https://pypi.org/project/plip/) | Protein-ligand interaction profiler. | profiled, not ported | – | – | GPL-2; RDKit / Open Babel underneath |
| [PoseBusters](https://pypi.org/project/posebusters/) | Plausibility checks for docked/generated ligand poses. | profiled, not ported | – | – | RDKit underneath |
| [PyBerny](https://pypi.org/project/pyberny/) | Molecular geometry optimizer based on the Berny algorithm. | profiled, not ported | – | – | < 10 ms per optimiser step |
| [PyProcar](https://pypi.org/project/pyprocar/) | Band structure and Fermi surface analysis. | profiled, not ported | – | – | GPL-3; plotting and VASP parsing |
| [pysisyphus](https://pypi.org/project/pysisyphus/) | Reaction path, TS search and IRC toolkit interfacing many QC codes. | profiled, not ported | – | – | optimiser driver around external QM codes |
| [PyXtal](https://pypi.org/project/pyxtal/) | Random crystal structure generation with symmetry constraints. | profiled, not ported | – | – | Python bookkeeping; an upstream fix, not a port |
| [QCElemental](https://pypi.org/project/qcelemental/) | Periodic table, physical constants and molecule models for QC (MolSSI). | profiled, not ported | – | – | ~1 ms per operation; validation bound |
| [SeeK-path](https://pypi.org/project/seekpath/) | Standardized k-point paths for band structures. | profiled, not ported | – | – | spglib (C) does the work |
| [Sella](https://pypi.org/project/sella/) | Saddle-point (transition state) and minimum optimizer for ASE. | profiled, not ported | – | – | < 10 ms per optimiser step |
| [spectrum_utils](https://pypi.org/project/spectrum_utils/) | MS/MS spectrum processing and plotting. | profiled, not ported | – | – | numba-compiled; mass parts use `chem_rs.pyteomics.install()` |
| [sumo](https://pypi.org/project/sumo/) | Publication-quality band structure and DOS plotting. | profiled, not ported | – | – | matplotlib and file I/O |
<!-- libraries:en:end -->

### Batch 1 coverage: elements, formulas, units, line notations

| Upstream (version tested) | Python module | What runs in Rust | Upstream licence |
|---|---|---|---|
| [SELFIES](https://github.com/aspuru-guzik-group/selfies) 2.2.0 | `chem_rs.selfies` | encoder and decoder, including kekulization (CPython `set.pop` order is emulated so the same Kekulé structure is chosen), constraints, `split_selfies`, `len_selfies`, label encoding | Apache-2.0 |
| [molmass](https://github.com/cgohlke/molmass) 2026.11.1 | `chem_rs.molmass` | formula parser, masses, composition, Hill formula, isotope spectrum (dense convolution) | BSD-3-Clause |
| [periodictable](https://github.com/python-periodictable/periodictable) 2.1.0 | `chem_rs.periodictable` | the pyparsing compound grammar, replayed as a PEG with identical whitespace, ordered-choice and no-backtrack semantics | public domain |
| [chemformula](https://github.com/molshape/ChemFormula) 1.5.1 | `chem_rs.chemformula` | clean-up, bracket resolution, element counting | MIT |
| [PyValem](https://github.com/xnx/pyvalem) 3.1.0 | `chem_rs.pyvalem` | the pyparsing formula grammar (prefixes, isotopes, radicals, charges, bracketed moieties) and the whole attribute builder (`formula`, `html`, `latex`, `slug`, `charge`, `natoms`, `rmm`, `atoms`, `atom_stoich`) | Apache-2.0 |
| [chemlib](https://github.com/harirakul/chemlib) 2.2.4 | `chem_rs.chemlib` | the two-regex formula parser (quirks included); element properties are read from chemlib's table once instead of a pandas boolean-mask lookup per *atom* | MIT |
| [PySMILES](https://github.com/pckroon/pysmiles) 2.1.1 | `chem_rs.pysmiles` | `correct_aromatic_rings`: networkx's blossom `max_weight_matching`, `biconnected_components`, `cycle_basis` and bounded `simple_cycles`, together with CPython set slot order, tuple hashing and networkx subgraph-view iteration rules, so the same matching and the same cycles come out | Apache-2.0 (networkx: BSD-3-Clause) |
| [mendeleev](https://github.com/lmmentel/mendeleev) 1.4.0 | `chem_rs.mendeleev` | nothing: the 200 ms per `element()` call is SQLAlchemy loading ~19,000 ORM rows. A per-process cache removes it (see below) | MIT |
| [Pint](https://github.com/hgrecco/pint) 0.24.4 | `chem_rs.pint` | nothing: scalar conversions are Python bookkeeping and arrays are already one NumPy multiply. `converter()` reuses Pint's own cached factor | BSD-3-Clause |

Every module also has `install()` / `uninstall()` (where it makes sense), which patch the upstream package itself so
that code built on it gets faster too: for example `chem_rs.pyvalem.install()` speeds up PyValem's `Reaction` and
`StatefulSpecies`, and `chem_rs.chemlib.install()` speeds up `Reaction.balance()` and `Combustion`.

### Batch 2 coverage: mass spectrometry, NMR and spectroscopy, electrochemistry

| Upstream (version tested) | Python module | What runs in Rust | Exactness | Upstream licence |
|---|---|---|---|---|
| [matchms](https://github.com/matchms/matchms) 1.0 | `chem_rs.matchms` | `CosineGreedy` and `ModifiedCosineGreedy`: peak matching, mergesort tie order and greedy assignment; `matrix()` runs all pairs on all cores (symmetric case computes half) | matches identical; scores to 1e-12 (upstream uses numba `fastmath`) | Apache-2.0 |
| [nmrsim](https://github.com/sametz/nmrsim) 0.7.1 | `chem_rs.nmrsim` | second-order spin Hamiltonian built directly per total-F*z* block and diagonalised per block (cyclic Jacobi), transitions from the block eigenvectors | to 1e-9; with degenerate levels the spectrum agrees to round-off, while the split into coincident lines is basis-dependent for nmrsim too | MIT |
| [Pyteomics](https://github.com/levitsky/pyteomics) 5.0 | `chem_rs.pyteomics` | plain-sequence `Composition`, `calculate_mass` (mono/average, ions, charge carriers), `fast_mass`, `fast_mass2`, `fragment_series`, `electrochem.charge`/`pI`, `achrom.calculate_RT` | **bit-identical**: dict order, CPython's compensated `sum()` and every `+=` are reproduced; modX, ProForma and unusual inputs go to Pyteomics | Apache-2.0 |
| [chemotools](https://github.com/paucablop/chemotools) 0.5 | `chem_rs.chemotools` | `AsLs`, `AirPls`, `ArPls` (and `WhittakerSmooth`): pentadiagonal Cholesky in LAPACK `dpbtf2` order, NumPy pairwise sums for the stopping tests, all spectra in parallel | to round-off (1e-8 of scale); the Rust solve is as accurate as LAPACK's | MIT |
| [impedance.py](https://github.com/ECSHackWeek/impedance.py) 1.7 | `chem_rs.impedance` | the circuit is parsed once instead of being written out with every frequency and `eval`-ed per objective call; `simulate()` evaluates many parameter sets in Rust | drop-in **bit-identical** (same fits); `simulate()` to 1e-12 | MIT |
| [pymzML](https://github.com/pymzml/pymzML) 2.7 | `chem_rs.pymzml`, `chem_rs.numpress` | MS-Numpress linear / pic / slof codec with the `pynumpress` API, byte-compatible with the reference `MSNumpress.cpp` | identical to pymzML's own decoder where that works | MIT (format: Apache-2.0) |

pymzML needs the optional Cython package `pynumpress` for numpress-compressed files: its pure-Python fallback is
called with a different signature and fails (its `decode_pic` also drops zero runs). `chem_rs.pymzml.install()`
plugs the Rust codec in, so those files read correctly without a compiler.

**Not ported, and why.** These libraries were profiled; their time is already spent in compiled code or in I/O,
so a Rust port would not pay back:

| Library | Where the time goes | Verdict |
|---|---|---|
| spectrum_utils 0.5 | numba-compiled peak processing; annotation goes through Pyteomics ProForma | already compiled; mass parts benefit from `chem_rs.pyteomics.install()` |
| nmrglue 0.12 | NumPy FFT/phase/baseline routines; file readers are `numpy.fromfile` | already vectorised |
| lmfit 1.3 | SciPy optimisers; the objective is user code | nothing to port in lmfit itself (use the Rust models, e.g. `chem_rs.impedance.simulate`) |
| brukeropus 1.4 | a few `struct.unpack` calls per block, data arrays via NumPy | file reads are already milliseconds |
| galvani 0.5 (GPL-3) | NumPy structured-dtype reads of BioLogic/Arbin files | already vectorised |

RamPy (GPL-2) is ported in the separate [`chem-rs-gpl`](copyleft/gpl) package: its Whittaker-type baselines build a
dense n × n matrix on every call, and a banded solve makes them 10–2,500× faster (see below).
| cellpy, BEEP | pandas group-bys over cycler data | pandas-bound; no single hot loop |

### Batch 3 coverage: quantum-chemistry and computational-chemistry tooling

| Upstream (version tested) | Python module | What runs in Rust | Exactness | Upstream licence |
|---|---|---|---|---|
| [MORFEUS](https://github.com/digital-chemistry-laboratory/morfeus) 0.8 | `chem_rs.morfeus` | `SASA`: surface points, neighbour occlusion and per-atom sums; `BuriedVolume`: sphere grid (NumPy `linspace`/`meshgrid` order) and buried mask; `ConeAngle`: the exact one-, two- and three-atom cone search (MORFEUS's default needs `libconeangle`, which has no wheels, so most installs run the slow Python search), with the winning cone rebuilt by MORFEUS's own functions; `SolidAngle`: all atoms' shadow tests in one pass | identical points, masks, areas, volumes and octants; identical cone angles, axes and tangent atoms; identical solid angles, G and masks | MIT |
| [xyz2graph](https://github.com/zotko/xyz2graph) 3.5 | `chem_rs.xyz2graph` | bond detection: a cell list instead of the dense n × n distance matrix, each pair evaluated with xyz2graph's own expression | identical bonds, lengths and order | ISC |

Most of this batch is glue around a quantum-chemistry program, and the program is where the time goes. Each library
below was installed and timed on real inputs:

| Library | Measured | Verdict |
|---|---|---|
| cclib 1.8 | 20–35 ms per Gaussian / ORCA log, spread over ~60 line-by-line `extract` branches | no single hot loop; a port would be a rewrite of every parser. Left as is |
| GoodVibes 4.4 | ~100 ms per frequency job, mostly parsing and printing | negligible next to the frequency job itself |
| geomeTRIC 1.1 | ~15 ms per step for internal-coordinate derivatives (76 atoms), cached | negligible next to a QM gradient |
| PyBerny 0.7 (MPL-2.0), Sella 2.6 (LGPL) | < 10 ms per optimiser step | same; not worth a separate wheel |
| QCElemental 0.51, Basis Set Exchange 0.12 | ~1 ms per molecule operation; ~8 ms per basis lookup (JSON read) | I/O and validation bound |
| IOData 1.0 (GPL-3) | NumPy reads of fchk / molden / wfn | already vectorised |
| ASE 3.29 (LGPL) | `neighbor_list` 17 ms for 2,048 Cu atoms; extxyz read 31 ms for 20 × 2,048 atoms (1.5 ms per frame) | `neighbor_list` is already C and extxyz is fast enough; the EMT calculator is ported in [`chem-rs-lgpl`](copyleft) (below) |
| ccinput 1.12 | 0.4 ms to write a Gaussian input for 60 atoms | string templating; nothing to gain |
| pysisyphus (GPL-3) | not profiled: an optimiser / IRC driver around external QM codes, like geomeTRIC | same verdict as geomeTRIC |

### Batch 4 coverage: materials

| Upstream (version tested) | Python module | What runs faster | Exactness | Upstream licence |
|---|---|---|---|---|
| [JARVIS-Tools](https://github.com/usnistgov/jarvis) 2026.6 | `chem_rs.jarvis` | `NeighborsAnalysis` (the structural half of CFID): supercell pair loop, angle and dihedral loops in Rust, BLAS's fused multiply-adds reproduced (checked at import) | identical arrays, `different_bond` dict, warnings and histograms | MIT |
| [matminer](https://github.com/hackingmaterials/matminer) 0.10 | `chem_rs.matminer` | `RadialDistributionFunction`, `PartialRadialDistributionFunction`: histograms from pymatgen's compiled neighbour list instead of 300,000 Python `PeriodicNeighbor` objects (no Rust needed) | identical features | BSD-3-Clause |
| [pymatgen](https://github.com/materialsproject/pymatgen) 2026.10 | `chem_rs.pymatgen` | XRD / neutron `get_unique_families`: one dict lookup per reflection instead of a pairwise permutation test (no Rust needed) | identical patterns, families and multiplicities | MIT |

Profiled and left alone:

| Library | Measured | Verdict |
|---|---|---|
| pymatgen `StructureMatcher`, `EwaldSummation`, `CrystalNN` | 76 ms (216 atoms), 81 ms (216 atoms), 3 ms per site | Cython assignment, NumPy sums and SciPy Voronoi underneath; no single Python loop to remove |
| SeeK-path 2.2 | 16 ms per structure | spglib (C) does the work |
| PyXtal 1.1 | 8–16 ms per random crystal; 60 % rebuilding a tolerance matrix | Python bookkeeping; caching it would be an upstream fix, not a port |
| diffpy.structure 3.5 | 75 ms for a 216-atom CIF | spread over the PyCifRW parser and symmetry helpers |
| hiPhive 1.5 | 0.29 s per 125-atom structure for the fit matrix, plus ~7 s of numba compilation on first use | already compiled with numba |
| sumo 3.0, PyProcar (GPL-3) | plotting and VASP-output parsing | matplotlib and file I/O bound |

### Batch 5 coverage: biomolecules and free energy

| Upstream (version tested) | Python module | What runs faster | Exactness | Upstream licence |
|---|---|---|---|---|
| [pymbar](https://github.com/choderalab/pymbar) 4.0 | `chem_rs.pymbar` | `statistical_inefficiency`, `detect_equilibration`, `subsample_correlated_data`, `integrated_autocorrelation_time`: correlation-function lags evaluated in parallel batches in Rust with NumPy's pairwise summation (AVX2 when available, never fused); `install()` also covers alchemlyb's equilibrium detection and decorrelation | identical values and types, including the float32 arrays inside `detect_equilibration` | MIT |
| [ProLIF](https://github.com/chemosim-lab/ProLIF) 2.2 | `chem_rs.prolif` | `VdWContact.detect`: all pair distances of a residue pair at once in RDKit's own order instead of one `Point3D.Distance` call per atom pair (no Rust needed) | identical fingerprints and metadata | Apache-2.0 |

Profiled and left alone:

| Library | Measured | Verdict |
|---|---|---|
| PROPKA 3.5 (LGPL-2.1) | 0.7 s for a 3,200-atom protein, 31 s for 20,900 atoms; quadratic loops in `radial_volume_desolvation` and `set_backbone_determinants` | ported in [`chem-rs-lgpl`](copyleft) (below): identical pKa values, 2–4× |
| PDB2PQR 3.8 | 2.8 s per protein spread over hundreds of small NumPy calls (hydrogen optimisation, debumping, quaternion fits) | no single hot loop; a port would be a rewrite |
| pymbar `MBAR` solver | 1.9 s for 20 states × 40,000 samples | NumPy/SciPy (or JAX) matrix work already |
| alchemlyb 2.5 | parsers and estimators on pandas / pymbar | covered through `chem_rs.pymbar.install()` |
| PoseBusters 0.6, PLIP 3.0 (GPL-2) | 0.3 s per complex, mostly RDKit / Open Babel | compiled code underneath |
| BioPandas 0.5, pdb-tools 2.7 | 21 ms per 3,200-atom PDB; streaming line filters | pandas / I/O bound |

### Batch 6: pure-Python cheminformatics

Profiled; nothing here pays back a port:

| Library | Measured | Verdict |
|---|---|---|
| Mordred (mordredcommunity 2.0, BSD-3) | 36 ms per drug-sized molecule for all 1,613 2D descriptors, 0.42 s for paclitaxel; the time is spread over the descriptor framework (dependency resolution, caching, hashing) | an exact rewrite of the Chi subgraph classification (its largest single part) gave only 1.09× end to end, so it was not shipped |
| Chython 3.8 (LGPL-3) | 18 µs per SMILES parse, 5 µs per Kekulé / aromatic pass | already compiled (Cython) |
| CGRtools | superseded by Chython; its source build fails on current Cython | no maintained target |

### Additions beyond a straight port

| Module | New | Notes |
|---|---|---|
| `selfies` | `encoder_batch`, `decoder_batch` (`errors="raise"` or `"none"`), NumPy `batch_selfies_to_labels` | multi-threaded, GIL released |
| `molmass` | `batch_mass` | NumPy array of masses for many formulas |
| `pyvalem` | `parse_batch`, `batch_mass` | parallel parse returning real `Formula` objects |
| `chemlib` | `batch_molar_mass` | summed in chemlib's own atom order, so values match bit for bit |
| `mendeleev` | cached `element()`, `properties(ids, columns)` | a DataFrame of many elements × many columns in one call |
| `pint` | `converter(src, dst)` | a callable for hot loops, identical to `Quantity(x, src).to(dst).magnitude` |
| `matchms` | multi-core `matrix()` | all-vs-all similarity for spectral libraries |
| `nmrsim` | `qm_spinsystem_batch` | many spin systems in parallel |
| `pyteomics` | `calculate_mass_batch`, `fast_mass_batch`, `fast_mass2_batch`, `pI_batch`, `charge_batch`, `calculate_RT_batch` | NumPy arrays for whole digests, bit-identical to the per-peptide calls |
| `impedance` | `simulate(circuit, parameter_sets, f)` | thousands of parameter sets per call (sweeps, Monte-Carlo error propagation) |
| `xyz2graph` | `bonds(xyz, radii)` | bonded index pairs as NumPy arrays; 100,000 atoms in about half a second |
| `pymbar` | `install()` also patches alchemlyb | equilibration detection for every λ window in a fraction of the time |
| `jarvis` | `NeighborsAnalysis` subclass and `install()` | CFID structural descriptors for whole databases in minutes instead of days |
| `numpress` | encoders and decoders | write and read MS-Numpress without a C compiler |

### Validation

`tests/` (1,097 test cases; the copyleft packages have 145 more) runs the installed upstream library and chem-rs on the same inputs and compares the
**complete observable result**: values, value types, key order, object identity where upstream shares objects,
exception types and messages, and log records.

| Library | Inputs | Compared |
|---|---|---|
| SELFIES | ~3,500 real molecules from the RDKit wheel's data files (canonical, Kekulé and random atom orders), plus fuzzed SELFIES | output strings, attribution, errors |
| molmass | random and real formulas, charges, isotopes, nested groups, malformed strings | every `Formula` property, spectrum peaks |
| periodictable | fuzzed formulas (about 70 % valid) | parsed structure, int/float types, density, errors |
| chemformula | fuzzed formulas with brackets, isotopes and noise | all properties and string formats |
| PyValem | 81 hand-picked edge cases and 6,000 fuzzed formulas (prefixes, isotopes, radicals, charges, malformed input) | every instance attribute, `repr`, `hash`, stoichiometric formulas; `Reaction` and `StatefulSpecies` after `install()` |
| chemlib | 10,000 fuzzed formulas, including newline and Unicode cases | parse result and key order; every `Element` attribute; molar mass bits |
| PySMILES | the RDKit corpus (3,528 SMILES), 2,400 randomly damaged SMILES (strict and non-strict, with logged warnings), 200 random graphs with arbitrary node keys | every node and edge attribute with its type, adjacency order, graph attributes, exceptions and log messages |
| mendeleev, Pint | all elements' main columns; 10 unit pairs incl. offset units | values (exact), errors |
| matchms | random and grid-aligned spectra (ties, near-tolerance peaks), 5 parameter sets | match counts (exact), scores (1e-12) |
| nmrsim | random 1–7-spin systems (symmetric, asymmetric, with diagonal J), degenerate A2 / A3X2 / ABX | peak lists (1e-9); spectra of degenerate systems |
| Pyteomics | ~5,000 random and damaged peptides incl. B/J/O/U/X/Z, custom `aa_comp` (SILAC, carbamidomethyl), 6 pK tables, 7 RC tables, ion types, charge carriers | `repr` and type of every result, warnings, exceptions |
| chemotools | synthetic Raman-like spectra, 9 parameter sets, tiny widths, sparse solver, `n_jobs` | corrected spectra and warm-start weights; sklearn `get_params`/`clone` |
| impedance.py | 9 circuits with all built-in elements, constants, custom elements, bad inputs | evaluations and fits (bit-identical), `simulate` (1e-12) |
| MS-Numpress | round trips, pymzML's reference decoder, corrupt input, an end-to-end numpress mzML read through pymzML | values and errors |
| xyz2graph | random molecules of 1–1,500 atoms at three densities, a lattice with pairs exactly on the bond threshold, duplicate atoms, a far outlier, `set_element_radius`, `remove` | bonds, lengths and order (exact) |
| pymbar | AR(1) series with three correlation times, a random walk, a drift into equilibrium, white noise, integer-valued, constant-tail, large-offset, 2- and 3-sample series; `fast`, `mintime`, `nskip`, `conservative`, explicit `g`; cross-correlation | values, types and errors (exact) |
| ProLIF | the bundled trajectory, 4 fingerprint settings (tolerance, CSD radii, counts), a missing radius; RDKit's distance on 20,000 random pairs | fingerprints and metadata (exact) |
| JARVIS-Tools | Si, NaCl, a perturbed perovskite and three random triclinic cells with mixed species; default and custom cut-offs; `max_n` truncation; `CFID` through `install()` | every `nbor_list` array and dict, warnings, RDF / ADF / DDF (exact) |
| matminer, pymatgen | 7 structures (cubic, hexagonal, tetragonal, triclinic, perturbed supercell, oxidation states), 3 RDF and 2 PRDF settings, XRD (Cu, Mo) and neutron patterns, 50 random hkl lists | features, patterns, families (exact) |
| MORFEUS | 14 RDKit-embedded ligands (phosphines, NHC, pyridine, water, a lone He) on Pd, 3 parameter sets each; for cone and solid angles also 20 phosphines and other ligands in 3 conformers and 160 RDKit-corpus molecules, exactly symmetric fans (ties everywhere), clashes, custom radii and densities | areas, volumes, point arrays, masks, sphere attributes, octants; cone angle, axis, tangent atoms, pruned atoms, warnings; solid angle, G and mask (all exact) |

### Benchmarks

Same inputs for both sides; upstream called the way its documentation shows. "Batch" uses all 4 cores of the test
machine (x86_64 cloud VM, Python 3.13). Minimum of 3 rounds. Reproduce with `python bench/run_benchmarks.py`;
raw numbers in [`bench/RESULTS.md`](bench/RESULTS.md).

| Library | Case | Size | Upstream | chem-rs (drop-in) | chem-rs batch (all cores) | Speed-up | Speed-up, batch |
|---|---|---|---:|---:|---:|---:|---:|
| selfies | encoder | 1,000 SMILES | 211 ms | 10.6 ms | 3.21 ms | 20× | 66× |
| selfies | decoder | 1,000 SELFIES | 172 ms | 6.35 ms | 1.96 ms | 27× | 88× |
| molmass | Formula(f).mass | 998 formulas | 21.8 ms | 3.56 ms | 1.12 ms | 6× | 20× |
| molmass | isotope spectrum C100H202 | 1 formula | 869 µs | 28 µs | – | 31× | – |
| periodictable | formula(f) | 998 formulas | 291 ms | 7.68 ms | – | 38× | – |
| chemformula | ChemFormula(f).formula_weight | 998 formulas | 398 ms | 4.27 ms | – | 93× | – |
| PyValem | Formula(f) | 998 formulas | 270 ms | 5.62 ms | 4.01 ms | 48× | 67× |
| chemlib | Compound(f).molar_mass() | 50 formulas | 445 ms | 2.87 ms | 154 µs | 155× | 2,894× |
| mendeleev | element(sym), repeated | 5 elements | 529 ms | 1.08 µs | – | 488,590× | – |
| Pint | scalar kJ/mol → kcal/mol | 10,000 values | 812 ms | 440 µs | – | 1,844× | – |
| PySMILES | read_smiles | 500 SMILES | 1.26 s | 212 ms | – | 6× | – |
| matchms | CosineGreedy all-vs-all | 300 × 300 spectra | 3.31 s | 16.5 ms | – | 201× | – |
| matchms | ModifiedCosineGreedy all-vs-all | 300 × 300 spectra | 3.77 s | 29.2 ms | – | 129× | – |
| nmrsim | qm_spinsystem (dense) | 6 spins | 7.96 ms | 536 µs | – | 15× | – |
| nmrsim | qm_spinsystem (dense) | 8 spins | 2.55 s | 8.61 ms | – | 296× | – |
| Pyteomics | calculate_mass(sequence=p) | 4,000 peptides | 148 ms | 42.4 ms | 1.18 ms | 3× | 126× |
| Pyteomics | calculate_mass(sequence=p, charge=2) | 4,000 peptides | 168 ms | 69.3 ms | 1.54 ms | 2× | 109× |
| Pyteomics | fast_mass2(p) | 4,000 peptides | 188 ms | 15.7 ms | 1.39 ms | 12× | 135× |
| Pyteomics | electrochem.pI(p) | 4,000 peptides | 113 ms | 27 ms | 3.69 ms | 4× | 31× |
| Pyteomics | achrom.calculate_RT(p) | 4,000 peptides | 189 ms | 13.2 ms | 3.8 ms | 14× | 50× |
| Pyteomics | fragment_series(p) | 500 peptides | 14.4 ms | 5.2 ms | – | 3× | – |
| chemotools | AsLs().transform | 200 × 1,000 spectra | 126 ms | 16.7 ms | – | 7× | – |
| chemotools | AirPls().transform | 200 × 1,000 spectra | 108 ms | 13.8 ms | – | 8× | – |
| chemotools | ArPls().transform | 200 × 1,000 spectra | 428 ms | 53.4 ms | – | 8× | – |
| impedance.py | circuit_fit, R-p(R-Wo,CPE)-L | 70 frequencies | 119 ms | 19.7 ms | – | 6× | – |
| impedance.py | evaluate parameter sets | 2,000 sets × 70 freq | 1.34 s | 213 ms | 9.13 ms | 6× | 147× |
| pymzML | MS-Numpress linear decode | 5,000 values | 16 ms | 95 µs | – | 169× | – |
| MORFEUS | SASA(elements, coords) | 14 ligands + Pd | 585 ms | 163 ms | – | 4× | – |
| MORFEUS | BuriedVolume(..., 1) | 14 ligands + Pd | 539 ms | 105 ms | – | 5× | – |
| MORFEUS | ConeAngle(..., method='internal') | 14 ligands + Pd | 392 ms | 7.55 ms | – | 52× | – |
| MORFEUS | ConeAngle, P(tBu)3 | 1 ligand | 294 ms | 3.65 ms | – | 80× | – |
| MORFEUS | SolidAngle(..., 1) | 14 ligands + Pd | 143 ms | 28.4 ms | – | 5× | – |
| pymatgen | XRDCalculator().get_pattern | 216 atoms | 312 ms | 104 ms | – | 3× | – |
| matminer | RadialDistributionFunction | 216 atoms, 20 Å | 1.57 s | 19.2 ms | – | 82× | – |
| matminer | PartialRadialDistributionFunction | 216 atoms, 20 Å | 2.02 s | 26.2 ms | – | 77× | – |
| JARVIS-Tools | NeighborsAnalysis.get_all_distributions | 8 atoms | 2.52 s | 26 ms | – | 97× | – |
| JARVIS-Tools | NeighborsAnalysis.get_all_distributions | 32 atoms | 3.80 s | 38.7 ms | – | 98× | – |
| pymbar | timeseries.detect_equilibration | 20,000 samples | 2.05 s | 270 ms | – | 8× | – |
| pymbar | timeseries.subsample_correlated_data | 100,000-step random walk | 6.37 s | 569 ms | – | 11× | – |
| ProLIF | Fingerprint().run (default interactions) | 20 frames, 867 protein atoms | 2.38 s | 1.27 s | – | 2× | – |
| xyz2graph | MolGraph().read_xyz | 1,000 atoms | 28.7 ms | 4.86 ms | – | 6× | – |
| xyz2graph | MolGraph().read_xyz | 5,000 atoms | 912 ms | 18.2 ms | – | 50× | – |
| xyz2graph | MolGraph().read_xyz | 100,000 atoms | needs 240 GB | 540 ms | – | – | – |

The chemlib, mendeleev and Pint numbers come from removing repeated work (a pandas lookup per atom, an ORM query
per call, unit bookkeeping per scalar), not from Rust arithmetic, and are labelled that way above. PySMILES gains
less because the result has to be a networkx graph: building it is now most of the remaining time.
The Pyteomics drop-ins gain 3–16× per call (the rest is Python call overhead and building `Composition`
objects); the batch functions are where Rust shows. impedance.py's 7× fit speed-up is with bit-identical
iterates; `simulate()` is the Rust evaluator. MORFEUS gains 4–5× end to end on SASA and buried volume: the Rust part is now a few
milliseconds, and what remains is MORFEUS's own setup (radii, element conversion, Python objects). The cone angle gains 50–80×
because MORFEUS's Python search over atom triples disappears; a search whose decision sits within 1e-9 of one of
MORFEUS's tolerances, or whose quadratic is ill-conditioned for a triple, uses MORFEUS's own numbers for that part. xyz2graph's
upstream cost grows with n² in time and memory; its rows come from `bench/bench_xyz2graph.py`, run in a separate
environment because xyz2graph pins an older networkx. JARVIS's `get_all_distributions` on a 216-atom cell takes
19 s upstream and 0.1 s here (190×). The matminer and pymatgen gains come from skipping Python object construction and
a quadratic search, not from Rust, and are labelled that way above. The same goes for ProLIF. pymbar's timeseries code was
already NumPy-vectorised per lag, so its 8–11× comes from parallel lags and not building temporary arrays.

### MSP-LLM synthesis planning: `chem_rs.msp`

[MSP-LLM](https://arxiv.org/abs/2602.07543) (Noh et al., NeurIPS 2026) fine-tunes two LoRA adapters on Llama 3.1 8B
Instruct for inorganic solid-state synthesis: one predicts the precursors of a target (PP), the other the operation
sequence for a target and its precursors (SOP). `chem_rs.msp` is a clean-room rewrite of everything around the model,
in Rust (crate `cr-msp`) and without pymatgen. Generation stays in PyTorch, and the
[published adapters](https://huggingface.co/HeewoongNoh/Llama-3.1-8B-MSP-LLM-adapters) are downloaded from the Hub
when the planner starts; they are not part of chem-rs.

```python
from chem_rs import msp

planner = msp.Planner.from_pretrained()   # CUDA GPU, pip install "chem-rs[msp]", Llama 3.1 licence accepted on the Hub
for route in planner.plan("La0.7Sr0.3MnO3")[:3]:
    print(f"{route.score:.2f}", route.precursors, route.amounts, route.operations)
```

| Part | What it does |
|---|---|
| `pp_messages`, `sop_messages` | the prompts, byte-identical to the training data (checked against all 1,094 PP and SOP test prompts of the release) |
| `parse_outputs` | reads the Python-list answers, closes truncated ones (flagged), checks the group, type and operation vocabularies and every formula |
| `reduced_key` | formula normalisation with the same equality as pymatgen's `reduced_formula` (`Sr3Sm(PO4)3` = `Sr6Sm2P6O24`), tested against pymatgen on 4,100 fuzzed formulas |
| `material_group`, `types_present` | the paper's labelling rules; they reproduce all 1,094 gold labels of the test set |
| `evaluate`, `eval_pp`, `eval_sop`, `eval_msp`, `eval_msp_relaxed` | the paper's metrics (top-K exact match, NED, LCS-F1, multiset F1, relaxed MSP) |
| `coverage`, `mass_balance`, `check_precursor_sets` | every source element (metals, metalloids, P, S, Se) supplied; positive amounts that balance them, also when two precursors share an element (Si3N4 + SiO2) |
| `rerank_beams` | merges beam entries that name the same precursor set; optionally moves unbalanced sets down |
| `FrequencyBaseline` | the lookup-table baseline the paper does not report |
| `split_records`, `audit_split` | group-aware splits (formula text, reduced formula, chemical system) and a leakage audit |
| `Planner` | PP beam, checks, SOP on the `top_m` best balanced sets, routes ranked by joint beam probability; an optional `thermo(target, precursors, amounts)` scorer (for example a reaction energy) is added to the score |

What the released predictions show (paper Split 1, 1,094 test targets):

- **Exact reproduction.** Llama PP top-1/3/5/10 70.75 / 85.56 / 91.68 / 94.97 %, SOP top-10 exact 26.51 %
  (NED 0.7174, LCS 0.8075, F1 0.8353), MSP 4.75 / 9.69 / 13.35 / 18.19 %; Qwen likewise. Identical to an independent
  pymatgen-based scorer to 1e-12. (The released `llama_ver1_selected_precs.json` differs from the PP top-1 for 2
  targets; MSP is the same either way.)
- **The baseline the paper leaves out.** A frequency table reaches PP top-1/3/5/10 63.25 / 78.52 / 82.27 / 86.01 %,
  SOP top-K 7.40 / 13.44 / 18.01 / 25.05 % (model: 6.40 / 13.71 / 19.20 / 26.51 %, top-10 NED 0.7067 vs 0.7174) and
  MSP 4.20 / 8.14 / 10.69 / 15.72 % (the paper's best baseline: 3.75 % top-10). The model's PP advantage is real
  (+7.5 points top-1); its SOP advantage over a lookup table is small.
- **Leakage is smaller than feared.** "Target-disjoint" in the paper means distinct formula strings. Re-splitting
  the release by formula text (seed 42), 7.0 % of test targets have a training target with the same reduced formula
  and 57.4 % share a chemical system; split by chemical system, both are 0 %. Yet on Split 1 PP top-1 is 74.7 % for
  the 447 targets whose chemical system never occurs in training and 76.3 % for near-duplicates (L1 < 0.05), so
  near-duplicates do not inflate PP. Targets whose reduced formula is in training score only 49.3 %: the same
  compound is made from different precursors in different papers.
- **Chemistry checks are a guard, not a lever.** 99.94 % of the 10,851 recorded precursor sets cover and balance their
  target (the 7 that do not are extraction errors such as CuZrSe3 from Cu, Cu2Se and Zr). The models' top-1 sets
  balance 100 % (Llama) and 99.5 % (Qwen) of the time, so moving unbalanced sets down changes top-1 by 0.1 point at most.
- **Beam duplicates.** 35 % of Llama PP beams name the same set twice (another order, group label or spelling).
  Merging them frees slots: top-3 85.56 → 86.11 %, top-5 91.68 → 91.86 % (with the balance rerank 86.29 / 91.96 %).

Benchmarks (`bench/bench_msp.py`, 4 cores):

| Case | Size | Reference | Reference time | chem_rs.msp | Speed-up |
|---|---|---|---:|---:|---:|
| reduced formula of every name | 81,810 formulas | pymatgen `reduced_formula` | 964 ms | 22.3 ms | 43× |
| parse beam outputs | 20,000 answers | `ast.literal_eval` (no checks) | 304 ms | 49.1 ms | 6× |
| PP top-K exact match | 2,000 targets × 10 beams | the paper's scorer (pymatgen + `ast`) | 1.43 s | 26.6 ms | 54× |
| SOP top-K exact match | 2,000 targets × 10 beams | the paper's scorer | 231 ms | 21.1 ms | 11× |
| split audit (nearest L1 neighbour) | 400 test × 1,600 train | NumPy + pymatgen | 88.7 ms | 11.4 ms | 8× |
| paper Split 1, PP + SOP + MSP | 1,094 targets | the paper's scorer | 905 ms | 37.9 ms | 24× |

`tests/test_msp.py` checks all of the above; with `MSP_LLM_DATA` pointing at the MSP-LLM release it also reproduces
the paper's tables and every test prompt. The planner is tested with a stand-in generator: the adapters themselves
have not been run from chem-rs yet (no GPU here). `HFGenerator` follows the release's inference script (4-bit NF4 base,
chat template, beam search with 10 beams, 128 new tokens for PP and 256 for SOP).

**Built with Llama.** The adapters are Llama 3.1 derivatives under the Llama 3.1 Community License and Acceptable Use
Policy. The MSP-LLM repository has no licence, so none of its code is included; `cr-msp` is written from the paper and
the released data formats. The training data derive from the text-mined synthesis dataset of Kononova et al. (2019,
CC BY 4.0); chem-rs ships none of it.

### Themed packages: cryst-rs, spectra-rs, qc-rs

The three largest groups also ship under their own names, as thin packages in [`packages/`](packages) that depend on
`chem-rs` and expose its modules unchanged (`cryst_rs.jarvis is chem_rs.jarvis`), each with `install_all()`:

| Package | Modules |
|---|---|
| `cryst-rs` (materials) | `jarvis`, `matminer`, `pymatgen` |
| `spectra-rs` (spectroscopy, mass spectrometry, impedance) | `matchms`, `nmrsim`, `pyteomics`, `chemotools`, `impedance`, `numpress`, `pymzml` |
| `qc-rs` (quantum-chemistry tooling) | `morfeus`, `xyz2graph` |

### Copyleft packages: chem-rs-lgpl, chem-rs-gpl

Ports of LGPL and GPL code live in their own packages under [`copyleft/`](copyleft), each under its upstream's
licence, so that `chem-rs` itself stays MIT/Apache-2.0 and never depends on them:

| Package | Licence | Module | What runs in Rust | Results | Speed-up |
|---|---|---|---|---|---:|
| [`chem-rs-lgpl`](copyleft) | LGPL-2.1-only | `chem_rs_lgpl.ase` | ASE's `EMT` calculator: periodic-image neighbour search and both passes (energies, forces, stress) | to 1e-13 (NumPy's SIMD `exp` is not reproduced bit for bit) | 7–13× per MD step |
| [`chem-rs-lgpl`](copyleft) | LGPL-2.1-only | `chem_rs_lgpl.propka` | PROPKA's desolvation loop over all heavy atoms; ruling out backbone groups beyond every hydrogen-bond cutoff | identical pKa values and determinants | 2–4× per protein (31 s → 7 s at 20,900 atoms) |
| [`chem-rs-gpl`](copyleft/gpl) | GPL-2.0-only | `chem_rs_gpl.rampy` | RamPy's ALS, arPLS, drPLS and Whittaker baselines as O(n) banded solves (RamPy builds a dense n × n matrix per call) | to round-off | 10–2,500× |

Each has `install()`, tests against its upstream and its own benchmark script; see the package READMEs.

### Install

```bash
pip install maturin
maturin develop --release     # from the repository root
```

Each module imports its upstream library, so install the ones you use (`pip install selfies molmass pysmiles ...`).

### Roadmap

Batches 1 (formulas, line notations), 2 (mass spectrometry, NMR and spectroscopy, electrochemistry),
3 (quantum-chemistry tooling), 4 (materials) and 5 (biomolecules and free energy) are in this release; batch 6
(pure-Python cheminformatics) was profiled and needs no port. MORFEUS cone and solid angles were added after batch 6,
and the copyleft ports (ASE EMT, PROPKA, RamPy) ship as the separate packages described above. galvani and ASE's extxyz were
profiled and left alone (already vectorised / fast enough), so every Tier A library is now either ported or
documented. GPL and LGPL code stays out of this wheel, which remains permissively licensed.

### Licence

chem-rs is dual-licensed under MIT or Apache-2.0, at your option. The separate copyleft packages keep their upstreams' licences:
`chem-rs-lgpl` is LGPL-2.1-only and `chem-rs-gpl` is GPL-2.0-only. Ported code keeps its upstream licence; see the
`license` field of each crate and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

---

## 中文

chem-rs 把开源 Python 化学库里最耗时的部分移植到 Rust，再通过 PyO3 提供回 Python。
每个 `chem_rs.<库名>` 模块都是**原位替换**：名字、参数与上游一致，结果也一致，连值的类型、字典键顺序和异常信息都相同。
上游行为依赖 CPython 或 networkx 内部细节的地方（集合迭代顺序、字典顺序、匹配算法的平局处理），我们是逐位复刻，而不是近似。
Rust 路径覆盖不到的输入一律交回上游库处理，所以调用方除了速度以外看不到任何差别。

### 各库一览

本项目所依据的目录共列出 198 个 Python 化学库：16 个热力学与动力学库由 [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) 覆盖，
另有 8 个本身已含 Rust。其余 174 个里，有 117 个在分级时就排除了：时间已花在编译代码（43 个）、被封装的编译库（22 个）、GPU（22 个）
或网络、调度器、浏览器（30 个）上。剩下的 **57 个**（A 级）逐一安装并实测：其中 26 个现在有原位替换
（20 个用 Rust，其中 3 个在独立的 copyleft 包 `chem-rs-lgpl` 与 `chem-rs-gpl` 里；5 个用结果相同的纯 Python 快速路径或缓存；alchemlyb 经 `chem_rs.pymbar.install()` 覆盖），另外 31 个实测后写明了不移植的理由。
全部库及其分级见 [docs/LIBRARIES.md](docs/LIBRARIES.md)。

<!-- libraries:zh:begin -->
| 库 | 功能 | chem-rs 处理 | 模块 | 加速 | 说明 |
|---|---|---|---|---:|---|
| [ASE](https://pypi.org/project/ase/) | 原子模拟环境：搭建、运行与分析多种程序的原子尺度计算。 | Rust 移植 | `chem_rs_lgpl.ase` | 7–13× | LGPL，在 chem-rs-lgpl：EMT 计算器；`neighbor_list` 已是 C |
| [chemformula](https://pypi.org/project/chemformula/) | 解析与格式化化学式（LaTeX、HTML）。 | Rust 移植 | `chem_rs.chemformula` | 93× | 解析与元素计数 |
| [chemlib](https://pypi.org/project/chemlib/) | 教学用化学库：化学计量、配平、电化学。 | Rust 移植 | `chem_rs.chemlib` | 155× (批量 2,894×) | Rust 解析；大部分加速来自元素表只读一次 |
| [chemotools](https://pypi.org/project/chemotools/) | 化学计量学光谱预处理，scikit-learn 风格。 | Rust 移植 | `chem_rs.chemotools` | 7–8× | AsLS / AirPLS / ArPLS 基线 |
| [impedance.py](https://pypi.org/project/impedance/) | 电化学阻抗谱拟合。 | Rust 移植 | `chem_rs.impedance` | 6× 拟合, 147× 参数扫描 | 等效电路求值与 `simulate()` |
| [JARVIS-Tools](https://pypi.org/project/jarvis-tools/) | NIST JARVIS 材料数据与模拟工具包。 | Rust 移植 | `chem_rs.jarvis` | 97–190× | CFID `NeighborsAnalysis` |
| [matchms](https://pypi.org/project/matchms/) | 质谱导入、清洗与相似度比较。 | Rust 移植 | `chem_rs.matchms` | 129–201× | cosine / modified cosine 全对全 |
| [molmass](https://pypi.org/project/molmass/) | 分子质量、元素组成与同位素质量分布。 | Rust 移植 | `chem_rs.molmass` | 6–31× (批量 20×) | 解析、质量、同位素谱 |
| [MORFEUS](https://pypi.org/project/morfeus-ml/) | 立体与电子描述符（埋藏体积、Sterimol、锥角等）。 | Rust 移植 | `chem_rs.morfeus` | 4–5×; 锥角 52–80× | SASA、埋藏体积、锥角、立体角 |
| [nmrsim](https://pypi.org/project/nmrsim/) | 根据化学位移与耦合常数模拟 NMR 谱。 | Rust 移植 | `chem_rs.nmrsim` | 15–296× | 二阶自旋体系模拟 |
| [periodictable](https://pypi.org/project/periodictable/) | 周期表：原子量、同位素、X 射线/中子数据。 | Rust 移植 | `chem_rs.periodictable` | 38× | 化学式语法 |
| [PROPKA](https://pypi.org/project/propka/) | 预测蛋白中可电离基团的 pKa。 | Rust 移植 | `chem_rs_lgpl.propka` | 2–4× | LGPL，在 chem-rs-lgpl：去溶剂化与骨架搜索，pKa 完全一致 |
| [pymbar](https://pypi.org/project/pymbar/) | MBAR/BAR 自由能估计。 | Rust 移植 | `chem_rs.pymbar` | 8–11× | 时间序列：统计低效率、平衡检测、去相关 |
| [pymzML](https://pypi.org/project/pymzml/) | 快速解析 mzML 质谱文件。 | Rust 移植 | `chem_rs.pymzml`, `chem_rs.numpress` | 169× | MS-Numpress 编解码（并修好无 Cython 时读不了的问题） |
| [PySMILES](https://pypi.org/project/pysmiles/) | 轻量级 SMILES 读写库，输出 NetworkX 图。 | Rust 移植 | `chem_rs.pysmiles` | 6× | 芳香性：networkx 匹配与环 |
| [Pyteomics](https://pypi.org/project/pyteomics/) | 蛋白质组学/质谱数据：质量计算、文件解析。 | Rust 移植 | `chem_rs.pyteomics` | 2–14× (批量 31–135×) | 肽段质量、pI、保留时间、碎片 |
| [PyValem](https://pypi.org/project/pyvalem/) | 解析原子/分子态与化学式。 | Rust 移植 | `chem_rs.pyvalem` | 48× (批量 67×) | 化学式语法与属性 |
| [RamPy](https://pypi.org/project/rampy/) | 拉曼/红外光谱处理（基线、峰拟合）。 | Rust 移植 | `chem_rs_gpl.rampy` | 10–2,569× | GPL-2，在 chem-rs-gpl：带状求解代替稠密 n×n 矩阵 |
| [SELFIES](https://pypi.org/project/selfies/) | 100% 有效的分子字符串表示法，常用于生成模型。 | Rust 移植 | `chem_rs.selfies` | 20–27× (批量 66–88×) | 编码与解码 |
| [xyz2graph](https://pypi.org/project/xyz2graph/) | 将 XYZ 文件转换为分子图与 3D 图像。 | Rust 移植 | `chem_rs.xyz2graph` | 6–50× (10 万原子 0.5 s，上游需 240 GB) | 格子链表成键判断 |
| [matminer](https://pypi.org/project/matminer/) | 材料数据挖掘与特征化。 | Python 快速路径 | `chem_rs.matminer` | 77–82× | RDF / 偏 RDF 特征 |
| [mendeleev](https://pypi.org/project/mendeleev/) | 内容丰富的元素与同位素性质数据库。 | Python 快速路径 | `chem_rs.mendeleev` | 缓存 | 进程内缓存，免去每次约 19,000 行 ORM 加载 |
| [Pint](https://pypi.org/project/pint/) | 物理单位与换算。 | Python 快速路径 | `chem_rs.pint` | 1,844× (标量) | `converter()` 复用 Pint 自己缓存的换算因子 |
| [ProLIF](https://pypi.org/project/prolif/) | 从 MD 或对接结果生成蛋白-配体相互作用指纹。 | Python 快速路径 | `chem_rs.prolif` | 2× | 范德华接触 |
| [pymatgen](https://pypi.org/project/pymatgen/) | 材料分析：结构、相图、电子结构、VASP 等输入输出。 | Python 快速路径 | `chem_rs.pymatgen` | 3× | XRD 晶面族；结构匹配、Ewald、CrystalNN 已是编译代码 |
| [alchemlyb](https://pypi.org/project/alchemlyb/) | 标准化的炼金术自由能分析。 | 已覆盖 | `chem_rs.pymbar` | 8–11× | 其平衡检测与去相关，经 `chem_rs.pymbar.install()` |
| [Basis Set Exchange](https://pypi.org/project/basis_set_exchange/) | 高斯基组库及接口，支持多种格式输出。 | 实测，不移植 | – | – | 每次查询约 8 ms（读 JSON） |
| [BEEP](https://pypi.org/project/beep/) | 电池评估与早期预测（丰田研究院）。 | 实测，不移植 | – | – | pandas 分组运算 |
| [BioPandas](https://pypi.org/project/biopandas/) | 把 PDB/MOL2 文件读成 pandas 数据框。 | 实测，不移植 | – | – | 耗在 pandas |
| [brukeropus](https://pypi.org/project/brukeropus/) | 读取 Bruker OPUS 红外文件。 | 实测，不移植 | – | – | 读文件本来就是毫秒级 |
| [ccinput](https://pypi.org/project/ccinput/) | 为计算化学程序生成输入文件。 | 实测，不移植 | – | – | 0.4 ms 的字符串模板 |
| [cclib](https://pypi.org/project/cclib/) | 解析计算化学程序的输出文件。 | 实测，不移植 | – | – | 约 60 个逐行解析分支，没有单一热点 |
| [cellpy](https://pypi.org/project/cellpy/) | 电池循环数据处理。 | 实测，不移植 | – | – | pandas 分组运算 |
| [CGRtools](https://pypi.org/project/CGRtools/) | 基于反应缩合图（CGR）的反应表示与处理。 | 实测，不移植 | – | – | 已被 Chython 取代，无法构建 |
| [Chython](https://pypi.org/project/chython/) | 面向分子与反应的化学信息学库（CGRtools 的后继）。 | 实测，不移植 | – | – | 已用 Cython 编译 |
| [diffpy.structure](https://pypi.org/project/diffpy.structure/) | 晶体结构容器与解析器（DiffPy 项目）。 | 实测，不移植 | – | – | 时间分散在 PyCifRW 解析器 |
| [galvani](https://pypi.org/project/galvani/) | 读取 BioLogic 与 Arbin 电化学数据文件。 | 实测，不移植 | – | – | GPL-3；NumPy 结构化 dtype 读取，已向量化 |
| [geomeTRIC](https://pypi.org/project/geometric/) | 采用平移-转动内坐标的几何优化器。 | 实测，不移植 | – | – | 每步约 15 ms，远小于一次量化梯度 |
| [GoodVibes](https://pypi.org/project/goodvibes/) | 根据量化输出做准谐振热化学校正。 | 实测，不移植 | – | – | 每个任务约 100 ms，主要是解析和打印 |
| [hiPhive](https://pypi.org/project/hiphive/) | 非谐晶格动力学的力常数拟合。 | 实测，不移植 | – | – | 已用 numba 编译 |
| [IOData](https://pypi.org/project/qc-iodata/) | 读写多种量子化学文件格式（HORTON 生态）。 | 实测，不移植 | – | – | 已是 NumPy 向量化 |
| [lmfit](https://pypi.org/project/lmfit/) | 非线性最小二乘峰/曲线拟合，广泛用于光谱。 | 实测，不移植 | – | – | 时间在 SciPy 优化器和用户目标函数 |
| [Mordred](https://pypi.org/project/mordredcommunity/) | 可计算 1800 多种 2D/3D 分子描述符（社区维护版）。 | 实测，不移植 | – | – | 时间在描述符框架；Chi 精确重写仅 1.09× |
| [nmrglue](https://pypi.org/project/nmrglue/) | 读写与处理 NMR 数据（Bruker、Varian、NMRPipe 等）。 | 实测，不移植 | – | – | 已是 NumPy 向量化 |
| [pdb-tools](https://pypi.org/project/pdb-tools/) | 处理 PDB 文件的瑞士军刀。 | 实测，不移植 | – | – | 逐行流式过滤，耗在 I/O |
| [PDB2PQR](https://pypi.org/project/pdb2pqr/) | 为静电计算准备结构（质子化、电荷）。 | 实测，不移植 | – | – | 数百次小型 NumPy 调用，没有热点 |
| [PLIP](https://pypi.org/project/plip/) | 蛋白-配体相互作用分析器。 | 实测，不移植 | – | – | GPL-2；底层是 RDKit / Open Babel |
| [PoseBusters](https://pypi.org/project/posebusters/) | 检查对接或生成的配体构象是否合理。 | 实测，不移植 | – | – | 底层是 RDKit |
| [PyBerny](https://pypi.org/project/pyberny/) | 基于 Berny 算法的分子结构优化器。 | 实测，不移植 | – | – | 每步优化 < 10 ms |
| [PyProcar](https://pypi.org/project/pyprocar/) | 能带结构与费米面分析。 | 实测，不移植 | – | – | GPL-3；绘图与 VASP 输出解析 |
| [pysisyphus](https://pypi.org/project/pysisyphus/) | 反应路径、过渡态搜索与 IRC 工具，可调用多种量化程序。 | 实测，不移植 | – | – | 调用外部量化程序的优化驱动 |
| [PyXtal](https://pypi.org/project/pyxtal/) | 按对称性约束随机生成晶体结构。 | 实测，不移植 | – | – | Python 簿记，应在上游修，不需移植 |
| [QCElemental](https://pypi.org/project/qcelemental/) | 量子化学用周期表、物理常数和分子模型（MolSSI）。 | 实测，不移植 | – | – | 每次操作约 1 ms，耗在校验 |
| [SeeK-path](https://pypi.org/project/seekpath/) | 能带结构的标准化 k 点路径。 | 实测，不移植 | – | – | 主要计算在 spglib（C） |
| [Sella](https://pypi.org/project/sella/) | 用于 ASE 的鞍点（过渡态）与极小点优化器。 | 实测，不移植 | – | – | 每步优化 < 10 ms |
| [spectrum_utils](https://pypi.org/project/spectrum_utils/) | MS/MS 谱图处理与绘图。 | 实测，不移植 | – | – | 已用 numba 编译；质量部分可借 `chem_rs.pyteomics.install()` |
| [sumo](https://pypi.org/project/sumo/) | 出版级能带与态密度绘图。 | 实测，不移植 | – | – | matplotlib 与文件读写 |
<!-- libraries:zh:end -->

### 第 1 批：元素、化学式、单位、线性表示法

| 上游库（测试版本） | Python 模块 | 在 Rust 中运行的部分 | 上游许可 |
|---|---|---|---|
| SELFIES 2.2.0 | `chem_rs.selfies` | 编码与解码（含凯库勒化；模拟 CPython `set.pop` 顺序以选出同一个凯库勒结构）、约束、`split_selfies`、`len_selfies`、标签编码 | Apache-2.0 |
| molmass 2026.11.1 | `chem_rs.molmass` | 化学式解析、质量、组成、Hill 式、同位素分布（稠密卷积） | BSD-3-Clause |
| periodictable 2.1.0 | `chem_rs.periodictable` | pyparsing 化合物语法，按相同的空白、有序选择、不回溯语义重放 | 公共领域 |
| chemformula 1.5.1 | `chem_rs.chemformula` | 清洗、括号展开、元素计数 | MIT |
| PyValem 3.1.0 | `chem_rs.pyvalem` | pyparsing 化学式语法（前缀、同位素、自由基、电荷、括号片段）以及全部属性构建 | Apache-2.0 |
| chemlib 2.2.4 | `chem_rs.chemlib` | 双正则化学式解析（保留原有怪癖）；元素属性只从 chemlib 的表里读一次，不再对每个*原子*做一次 pandas 布尔掩码查询 | MIT |
| PySMILES 2.1.1 | `chem_rs.pysmiles` | `correct_aromatic_rings`：networkx 的带花最大权匹配、双连通分量、环基、有界简单环搜索，连同 CPython 集合槽位顺序、元组哈希和 networkx 子图视图迭代规则，保证得到同一个匹配和同一组环 | Apache-2.0（networkx：BSD-3-Clause） |
| mendeleev 1.4.0 | `chem_rs.mendeleev` | 不需要 Rust：每次 `element()` 的 200 ms 是 SQLAlchemy 加载约 19,000 行 ORM 数据，进程内缓存即可消除 | MIT |
| Pint 0.24.4 | `chem_rs.pint` | 不需要 Rust：标量换算的开销是 Python 对象簿记，数组换算本来就是一次 NumPy 乘法；`converter()` 复用 Pint 自己缓存的换算因子 | BSD-3-Clause |

各模块大多提供 `install()` / `uninstall()`，直接给上游包打补丁，让建立在它之上的代码一起变快，例如
`chem_rs.pyvalem.install()` 会加速 PyValem 的 `Reaction` 和 `StatefulSpecies`，`chem_rs.chemlib.install()` 会加速 `Reaction.balance()` 和 `Combustion`。

### 第 2 批：质谱、核磁与光谱、电化学

| 上游库（测试版本） | Python 模块 | 在 Rust 中运行的部分 | 一致性 | 上游许可 |
|---|---|---|---|---|
| matchms 1.0 | `chem_rs.matchms` | `CosineGreedy` 与 `ModifiedCosineGreedy`：峰匹配、mergesort 平局顺序、贪心分配；`matrix()` 用全部核心计算所有谱对（对称时只算一半） | 匹配数完全一致；得分误差 1e-12（上游用 numba `fastmath`） | Apache-2.0 |
| nmrsim 0.7.1 | `chem_rs.nmrsim` | 按总 F*z* 分块直接构建二阶自旋哈密顿量，逐块对角化（循环 Jacobi），由块本征向量求跃迁 | 1e-9；能级简并时谱图在舍入误差内一致，重合谱线之间的强度分配依赖基底，对 nmrsim 本身也一样 | MIT |
| Pyteomics 5.0 | `chem_rs.pyteomics` | 纯序列的 `Composition`、`calculate_mass`（单同位素/平均、离子类型、电荷载体）、`fast_mass`、`fast_mass2`、`fragment_series`、`electrochem.charge`/`pI`、`achrom.calculate_RT` | **逐位一致**：复刻字典顺序、CPython 带补偿的 `sum()` 和每一次 `+=`；modX、ProForma 与特殊输入交回 Pyteomics | Apache-2.0 |
| chemotools 0.5 | `chem_rs.chemotools` | `AsLs`、`AirPls`、`ArPls`（及 `WhittakerSmooth`）：按 LAPACK `dpbtf2` 顺序的五对角 Cholesky、停止判据用 NumPy 成对求和、所有谱并行 | 舍入误差内（量级的 1e-8）；Rust 求解与 LAPACK 精度相当 | MIT |
| impedance.py 1.7 | `chem_rs.impedance` | 电路只解析一次，不再在每次目标函数调用时把所有频率写成源码字符串再 `eval`；`simulate()` 在 Rust 中批量计算多组参数 | 原位替换**逐位一致**（拟合路径相同）；`simulate()` 1e-12 | MIT |
| pymzML 2.7 | `chem_rs.pymzml`、`chem_rs.numpress` | MS-Numpress linear / pic / slof 编解码，接口同 `pynumpress`，与参考实现 `MSNumpress.cpp` 字节兼容 | 与 pymzML 自带解码器（能用的部分）一致 | MIT（格式：Apache-2.0） |

pymzML 读取 numpress 压缩文件需要可选的 Cython 包 `pynumpress`；它的纯 Python 后备实现调用签名不符，会直接报错（其 `decode_pic` 还会丢掉连续的零）。
`chem_rs.pymzml.install()` 接入 Rust 编解码器，不装编译器也能正确读取这类文件。

**未移植的库及原因**（均已实测）：spectrum_utils（numba 已编译；注释部分走 Pyteomics ProForma，可受益于 `chem_rs.pyteomics.install()`）、
nmrglue（NumPy FFT/相位/基线，读文件用 `numpy.fromfile`）、lmfit（时间花在 SciPy 优化器和用户目标函数上）、brukeropus（每块几次 `struct.unpack`，读文件本来就是毫秒级）、
galvani（GPL-3，NumPy 结构化 dtype 读取，已向量化）、
cellpy 与 BEEP（pandas 分组运算，没有单一热点）。
RamPy（GPL-2）已移植到独立的 [`chem-rs-gpl`](copyleft/gpl) 包：它的 Whittaker 类基线每次调用都构造稠密的 n × n 矩阵，改为带状求解后快 10–2,500 倍（见下文）。

### 第 3 批：量子化学与计算化学工具

| 上游库（测试版本） | Python 模块 | 在 Rust 中运行的部分 | 一致性 | 上游许可 |
|---|---|---|---|---|
| MORFEUS 0.8 | `chem_rs.morfeus` | `SASA`：表面点、邻近原子遮挡与逐原子求和；`BuriedVolume`：球形网格（按 NumPy `linspace`/`meshgrid` 顺序）与埋藏掩码；`ConeAngle`：精确的单原子、双原子、三原子锥搜索（MORFEUS 默认要用 `libconeangle`，它没有 wheel，所以大多数安装跑的是很慢的 Python 搜索），胜出的锥再用 MORFEUS 自己的函数重建；`SolidAngle`：所有原子的遮挡判断一次完成 | 点、掩码、面积、体积、卦限完全一致；锥角、锥轴、切点原子完全一致；立体角、G 与掩码完全一致 | MIT |
| xyz2graph 3.5 | `chem_rs.xyz2graph` | 成键判断：用格子链表代替稠密 n × n 距离矩阵，每对原子用 xyz2graph 自己的表达式计算 | 键、键长、顺序完全一致 | ISC |

这一批大多是量化程序外围的胶水代码，时间花在量化程序本身。以下各库均已安装并用真实输入实测：
cclib（每个 Gaussian/ORCA 日志 20–35 ms，分散在约 60 个逐行 `extract` 分支里，没有单一热点，移植等于重写全部解析器，保持原样）、
GoodVibes（每个频率任务约 100 ms，主要是解析和打印，相对频率计算本身可忽略）、geomeTRIC（76 原子内坐标导数每步约 15 ms 且有缓存，相对量化梯度可忽略）、
PyBerny（MPL-2.0）与 Sella（LGPL）（每步优化 < 10 ms）、QCElemental 与 Basis Set Exchange（每次分子操作约 1 ms，每次基组查询约 8 ms，受 I/O 与校验限制）、
IOData（GPL-3，fchk/molden/wfn 用 NumPy 读取，已向量化）、ASE（LGPL；2,048 个 Cu 原子的 `neighbor_list` 17 ms 已是 C 实现，
20 × 2,048 原子 extxyz 读取 31 ms，每帧 1.5 ms，已经够快；EMT 计算器已移植到下文的 `chem-rs-lgpl`）、ccinput（60 原子的 Gaussian 输入 0.4 ms，只是字符串模板）、pysisyphus（GPL-3，未实测；和 geomeTRIC 一样是外部量化程序的优化/IRC 驱动）。

### 第 4 批：材料

| 上游库（测试版本） | Python 模块 | 加速的部分 | 一致性 | 上游许可 |
|---|---|---|---|---|
| JARVIS-Tools 2026.6 | `chem_rs.jarvis` | `NeighborsAnalysis`（CFID 的结构部分）：超胞原子对循环、键角与二面角循环改用 Rust，并复现 BLAS 的融合乘加（导入时自动检测） | 数组、`different_bond` 字典、警告与直方图完全一致 | MIT |
| matminer 0.10 | `chem_rs.matminer` | `RadialDistributionFunction`、`PartialRadialDistributionFunction`：直接用 pymatgen 编译好的近邻表做直方图，不再构建 30 万个 Python `PeriodicNeighbor` 对象（无需 Rust） | 特征完全一致 | BSD-3-Clause |
| pymatgen 2026.10 | `chem_rs.pymatgen` | XRD/中子衍射的 `get_unique_families`：每个衍射点一次字典查找，代替两两排列比较（无需 Rust） | 图谱、晶面族与多重度完全一致 | MIT |

实测后未移植：pymatgen 的 `StructureMatcher`、`EwaldSummation`、`CrystalNN`（底层是 Cython 指派、NumPy 求和与 SciPy Voronoi）、
SeeK-path（spglib 完成主要计算）、PyXtal（每个随机晶体 8–16 ms，60% 用于重建容差矩阵，属于上游可缓存的问题）、diffpy.structure（时间分散在 PyCifRW 解析器中）、
hiPhive（已用 numba 编译；首次调用约 7 秒 JIT 编译）、sumo 与 PyProcar（GPL-3；绘图与 VASP 输出解析）。

### 第 5 批：生物大分子与自由能

| 上游库（测试版本） | Python 模块 | 加速的部分 | 一致性 | 上游许可 |
|---|---|---|---|---|
| pymbar 4.0 | `chem_rs.pymbar` | `statistical_inefficiency`、`detect_equilibration`、`subsample_correlated_data`、`integrated_autocorrelation_time`：相关函数的各个滞后在 Rust 中分批并行计算，求和顺序与 NumPy 的成对求和一致（有 AVX2 时启用，绝不融合乘加）；`install()` 同时覆盖 alchemlyb 的平衡检测与去相关 | 数值与类型完全一致，包括 `detect_equilibration` 内部的 float32 数组 | MIT |
| ProLIF 2.2 | `chem_rs.prolif` | `VdWContact.detect`：一次算出残基对的全部原子距离（按 RDKit 自己的运算顺序），不再每对原子调用一次 `Point3D.Distance`（无需 Rust） | 指纹与元数据完全一致 | Apache-2.0 |

PROPKA（LGPL-2.1；3,200 原子蛋白 0.7 s，20,900 原子 31 s，时间在 `radial_volume_desolvation` 与 `set_backbone_determinants` 两个平方复杂度循环）已移植到下文的 `chem-rs-lgpl`，pKa 完全一致，快 2–4 倍。实测后未移植：PDB2PQR（每个蛋白 2.8 s，分散在数百个小 NumPy 调用中，没有单一热点）、
pymbar 的 `MBAR` 求解器（已是 NumPy/SciPy/JAX 矩阵运算）、alchemlyb（通过 `chem_rs.pymbar.install()` 受益）、PoseBusters 与 PLIP（GPL-2；主要是 RDKit/Open Babel）、
BioPandas 与 pdb-tools（pandas 与 I/O 受限）。

### 第 6 批：纯 Python 化学信息学

实测后均不值得移植：Mordred（mordredcommunity，BSD-3；全部 1,613 个 2D 描述符每个药物分子 36 ms、紫杉醇 0.42 s，时间分散在描述符框架本身；
对其中最大单项 Chi 子图分类做了精确重写，端到端只快 1.09 倍，因此没有发布）、Chython（LGPL-3；每个 SMILES 解析 18 µs，已用 Cython 编译）、
CGRtools（已被 Chython 取代，在当前 Cython 下无法从源码构建）。

### 新增功能

`selfies` 的多线程批量编解码与 NumPy 标签矩阵；`molmass`、`pyvalem`、`chemlib` 的批量质量接口（chemlib 的批量结果按其原子顺序累加，逐位一致）；
`pyvalem.parse_batch` 并行返回真正的 `Formula` 对象；`mendeleev.properties()` 一次取多元素 × 多列；`pint.converter()` 供热循环使用。
第 5 批：`pymbar.install()` 同时加速 alchemlyb，每个 λ 窗口的平衡检测只需原来的一小部分时间。
第 4 批：`jarvis.NeighborsAnalysis` 与 `install()`，整库计算 CFID 结构描述符从数天缩短到数分钟。
第 3 批：`xyz2graph.bonds()` 直接返回成键原子对的 NumPy 数组，十万原子约半秒。
第 2 批：`matchms` 多核全对全相似度矩阵；`nmrsim.qm_spinsystem_batch` 并行模拟多个自旋体系；`pyteomics` 的一组批量函数（整个酶切产物一次算出质量、pI、电荷、保留时间，
与逐条调用逐位一致）；`impedance.simulate()` 一次计算上千组参数（参数扫描、蒙特卡洛误差传递）；`numpress` 编解码器，无需 C 编译器即可读写 MS-Numpress。

### 验证

`tests/`（1,097 个测试用例；copyleft 包另有 145 个）在同样的输入上分别调用已安装的上游库和 chem-rs，比较**全部可观察结果**：数值、类型、键顺序、
上游共享对象时的对象身份、异常类型与信息、日志记录。语料包括 RDKit wheel 自带数据中的约 3,500 个真实分子（规范、凯库勒式、随机原子顺序）、
数千个随机生成与随机破坏的化学式和 SMILES（严格与非严格模式），以及节点编号任意的随机图。
第 2 批另有：随机与网格对齐的质谱（平局、贴近容差的峰）、1–7 自旋随机体系与简并体系、约 5,000 条随机与破损肽段（含 B/J/O/U/X/Z、自定义组成、6 套 pK、7 套保留系数）、
合成拉曼谱、9 种等效电路（全部内置元件、常量、自定义元件、错误输入），以及经 pymzML 端到端读取的 numpress mzML 文件。
第 3 批：14 个由 RDKit 嵌入、配位到 Pd 上的配体（膦、NHC、吡啶、水、单个 He），每个 3 组参数，逐项精确比较面积、体积、点阵、掩码、球属性与卦限；锥角与立体角另用 20 种膦等配体的各 3 个构象、160 个 RDKit 语料分子、完全对称的扇形结构（处处平局）、原子重叠、自定义半径与点密度，锥角、锥轴、切点原子、剪枝后的原子、警告、立体角、G 与掩码全部完全一致；第 5 批：pymbar（三种相关时间的 AR(1) 序列、随机游走、趋于平衡的漂移、白噪声、整数值、常数尾、大偏移、2 与 3 个样本的序列，以及 `fast`、`mintime`、`nskip`、`conservative`、显式 `g`、互相关）与 ProLIF（自带轨迹、4 种指纹设置、缺失半径）全部逐位一致；第 4 批：JARVIS（Si、NaCl、扰动钙钛矿、三个混合元素的随机三斜晶胞、`max_n` 截断、经 `install()` 的 `CFID`）与 matminer/pymatgen（7 种结构、多组 RDF/PRDF 参数、Cu/Mo 靶 XRD 与中子衍射、50 组随机晶面指数）全部逐位一致；xyz2graph：1–1,500 原子、三种密度的随机分子，键长恰好落在阈值上的晶格、重复原子、远处离群原子，以及 `set_element_radius`、`remove`，键、键长与顺序完全一致。

### 基准

见上方英文表格（同一组输入；“批量”使用测试机全部 4 个核心；取 3 轮最小值；用 `python bench/run_benchmarks.py` 复现）。
chemlib、mendeleev、Pint 的加速来自去掉重复工作（每个原子一次 pandas 查询、每次调用一次 ORM 查询、每个标量一次单位簿记），
不是来自 Rust 运算，表中已如实标注。PySMILES 加速较小，是因为结果必须是 networkx 图，构建这个图现在占了剩余时间的大部分。
Pyteomics 的原位替换每次调用快 3–16 倍（剩下的是 Python 调用开销和构建 `Composition` 对象），批量函数才体现 Rust 的速度；MORFEUS 的 SASA 与埋藏体积端到端快 4–5 倍：Rust 部分只剩几毫秒，其余是 MORFEUS 自身的准备工作（半径、元素转换、Python 对象）；锥角快 50–80 倍，因为 MORFEUS 对原子三元组的 Python 搜索没有了；若某个判断离 MORFEUS 的容差不到 1e-9，或某个三元组的二次方程病态，这一部分就改用 MORFEUS 自己的数值。
xyz2graph 上游的时间和内存都随 n² 增长：5,000 原子快 50 倍，100,000 原子上游需要 240 GB 内存，chem-rs 约 0.5 秒（`bench/bench_xyz2graph.py`，因 xyz2graph 锁定旧版 networkx 需在独立环境运行）。
JARVIS 的 `get_all_distributions` 在 216 原子晶胞上从 19 秒降到 0.1 秒（190 倍）；matminer 与 pymatgen 的加速来自省去 Python 对象构建和平方复杂度的搜索，不是来自 Rust，表中已如实标注；ProLIF 同理。pymbar 的时间序列代码本来就按滞后向量化，8–11 倍来自并行计算各滞后、不再构建临时数组。
impedance.py 的拟合快 7 倍且迭代过程逐位相同，`simulate()` 是 Rust 求值器。

### MSP-LLM 合成路线规划：`chem_rs.msp`

[MSP-LLM](https://arxiv.org/abs/2602.07543)（Noh 等，NeurIPS 2026）在 Llama 3.1 8B Instruct 上微调了两个 LoRA 适配器，用于无机固相合成：
一个预测目标物的前驱体（PP），一个根据目标物与前驱体预测操作序列（SOP）。`chem_rs.msp` 把模型之外的全部环节用 Rust 重新写了一遍（crate `cr-msp`，
不依赖 pymatgen，未复制原代码）。生成仍在 PyTorch 中完成，[已发布的适配器](https://huggingface.co/HeewoongNoh/Llama-3.1-8B-MSP-LLM-adapters)
在规划器启动时从 Hub 下载，不随 chem-rs 分发。

```python
from chem_rs import msp

planner = msp.Planner.from_pretrained()   # 需 CUDA GPU、pip install "chem-rs[msp]"，并在 Hub 上接受 Llama 3.1 许可
for route in planner.plan("La0.7Sr0.3MnO3")[:3]:
    print(f"{route.score:.2f}", route.precursors, route.amounts, route.operations)
```

组成：与训练数据逐字节一致的提示词（`pp_messages`、`sop_messages`，已对照发布数据中全部 1,094 条 PP 与 SOP 测试提示）；容错的答案解析（`parse_outputs`，
截断的输出会补全并标记，同时校验类别、前驱体类型、操作词表和每个化学式）；与 pymatgen `reduced_formula` 判等规则相同的化学式规范化（`reduced_key`，
`Sr3Sm(PO4)3` = `Sr6Sm2P6O24`，在 4,100 个随机化学式上与 pymatgen 对照）；论文的标注规则（`material_group`、`types_present`，复现测试集全部 1,094 个标注）；
论文的全部指标（`evaluate` 等）；化学检查（`coverage`、`mass_balance`：源元素齐全、存在全部为正的配比，两种前驱体提供同一元素时也能判断，如 Si3N4 + SiO2）；
束搜索去重重排（`rerank_beams`）；论文没有报告的频率基线（`FrequencyBaseline`）；按化学式、约化式或化学体系的分组划分与泄漏审计（`split_records`、`audit_split`）；
以及 `Planner`：PP 束搜索 → 化学检查 → 对最好的 `top_m` 组配平前驱体做 SOP → 按联合束概率排序，可选的 `thermo(target, precursors, amounts)` 热力学打分（如反应能）加到总分上。

在发布的预测结果上（论文 Split 1，1,094 个测试目标）：

- **逐项复现。** Llama 的 PP top-1/3/5/10 为 70.75 / 85.56 / 91.68 / 94.97 %，SOP top-10 精确匹配 26.51 %（NED 0.7174、LCS 0.8075、F1 0.8353），
  MSP 4.75 / 9.69 / 13.35 / 18.19 %，Qwen 同样一致；与独立的 pymatgen 实现相差不超过 1e-12。
- **论文缺的基线。** 一张频率表就能做到 PP 63.25 / 78.52 / 82.27 / 86.01 %，SOP top-K 7.40 / 13.44 / 18.01 / 25.05 %（模型 6.40 / 13.71 / 19.20 / 26.51 %），
  MSP 4.20 / 8.14 / 10.69 / 15.72 %（论文最好的基线 top-10 只有 3.75 %）。PP 上模型的优势是真的（top-1 高 7.5 个点），SOP 上比查表只好一点。
- **泄漏没有担心的那么严重。** 论文的“目标不重叠”指化学式字符串不同。按字符串重新划分时，7.0 % 的测试目标在训练集里有约化式相同的化合物，
  57.4 % 共享化学体系；按化学体系划分则都是 0 %。但在 Split 1 上，化学体系从未在训练集出现的 447 个目标 PP top-1 为 74.7 %，近似重复（L1 < 0.05）的为 76.3 %，
  近似重复并没有抬高 PP。约化式在训练集出现过的目标反而只有 49.3 %：同一个化合物在不同论文里用不同前驱体合成。
- **化学检查是护栏，不是杠杆。** 10,851 条记录的前驱体中 99.94 % 能覆盖并配平目标（不能的 7 条是抽取错误，如 CuZrSe3 用 Cu、Cu2Se、Zr，硒不够）。
  模型的 top-1 配平率为 100 %（Llama）与 99.5 %（Qwen），所以把不能配平的候选往后排，top-1 最多变 0.1 个点。
- **束内重复。** 35 % 的 Llama PP 束里同一组前驱体出现了两次（顺序、类别标签或写法不同）。合并后腾出位置：top-3 85.56 → 86.11 %，top-5 91.68 → 91.86 %
  （再加配平重排为 86.29 / 91.96 %）。

基准见上方英文表格（`bench/bench_msp.py`）：论文 Split 1 的完整评测快 24 倍，PP 打分快 54 倍，化学式规范化快 43 倍。`tests/test_msp.py` 覆盖以上全部；
设置 `MSP_LLM_DATA` 指向 MSP-LLM 发布数据时还会复现论文表格与每一条测试提示。规划器目前只用替身生成器测试过，适配器本身还没有在 chem-rs 里跑过（这里没有 GPU）；
`HFGenerator` 按发布的推理脚本设置（4-bit NF4 底座、对话模板、10 束搜索、PP 128 与 SOP 256 个新 token）。

**Built with Llama。** 适配器是 Llama 3.1 的衍生模型，受 Llama 3.1 社区许可与可接受使用政策约束。MSP-LLM 仓库没有许可证，因此不包含其任何代码；
`cr-msp` 依据论文与发布的数据格式编写。训练数据来自 Kononova 等（2019，CC BY 4.0）的文本挖掘合成数据集，chem-rs 不包含这些数据。

### 主题包：cryst-rs、spectra-rs、qc-rs

最大的三组模块另以独立名字发布：[`packages/`](packages) 中的轻量包依赖 `chem-rs`，原样提供其模块（`cryst_rs.jarvis is chem_rs.jarvis`），
并各带 `install_all()`。`cryst-rs`（材料）：`jarvis`、`matminer`、`pymatgen`；`spectra-rs`（谱学、质谱、阻抗）：`matchms`、`nmrsim`、
`pyteomics`、`chemotools`、`impedance`、`numpress`、`pymzml`；`qc-rs`（量化工具）：`morfeus`、`xyz2graph`。

### Copyleft 包：chem-rs-lgpl、chem-rs-gpl

LGPL 与 GPL 代码的移植放在 [`copyleft/`](copyleft) 下的独立包里，各自沿用上游许可，因此 `chem-rs` 本身始终是 MIT/Apache-2.0，也不依赖它们：
[`chem-rs-lgpl`](copyleft)（LGPL-2.1-only）：`chem_rs_lgpl.ase` 是 ASE 的 `EMT` 计算器（周期镜像邻居搜索与两遍计算，能量、力、应力误差 1e-13，每个 MD 步快 7–13 倍）；
`chem_rs_lgpl.propka` 是 PROPKA 的去溶剂化循环与骨架基团筛除（pKa 与各项贡献完全一致，每个蛋白快 2–4 倍，20,900 原子从 31 秒降到 7 秒）。
[`chem-rs-gpl`](copyleft/gpl)（GPL-2.0-only）：`chem_rs_gpl.rampy` 把 RamPy 的 ALS、arPLS、drPLS、Whittaker 基线改为 O(n) 带状求解（RamPy 每次调用都构造稠密的 n × n 矩阵），
结果在舍入误差内一致，快 10–2,500 倍。每个包都有 `install()`、与上游的对照测试和自己的基准脚本，详见各包 README。

### 安装

```bash
pip install maturin
maturin develop --release     # 在仓库根目录执行
```

每个模块都会导入对应的上游库，请安装你要用的那些（`pip install selfies molmass pysmiles ...`）。

### 路线图与许可

本次发布包含第 1 批（化学式、线性表示法）、第 2 批（质谱、核磁与光谱、电化学）、第 3 批（量化工具）、第 4 批（材料）和第 5 批（生物大分子与自由能）；第 6 批（纯 Python 化学信息学）已实测，无需移植。第 6 批之后又加入了 MORFEUS 的锥角与立体角；copyleft 部分（ASE EMT、PROPKA、RamPy）作为上文的两个独立包发布。galvani 与 ASE 的 extxyz 实测后不移植（已向量化 / 已经够快），因此 A 级所有库都已移植或写明了理由。
GPL/LGPL 的移植会放进独立 wheel，本 wheel 始终保持宽松许可。chem-rs 以 MIT 或 Apache-2.0 双许可发布（任选其一），独立的 copyleft 包沿用上游许可（`chem-rs-lgpl` 为 LGPL-2.1-only，`chem-rs-gpl` 为 GPL-2.0-only）；移植代码保留上游许可，
见各 crate 的 `license` 字段与 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。

维护者：**Fe（[@FelixJiashengFu](https://github.com/FelixJiashengFu)）**，见 [CONTRIBUTORS.md](CONTRIBUTORS.md)。
