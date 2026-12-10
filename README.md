# chem-rs

**English** · [简体中文](README.zh-CN.md) · [User guide](docs/USER-GUIDE.md) · [Benchmarks](docs/BENCHMARKS.md) · [Library catalogue](docs/LIBRARIES.md)

[![CI](https://github.com/FelixJiashengFu/chem-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/FelixJiashengFu/chem-rs/actions/workflows/ci.yml)

chem-rs accelerates selected paths in Python chemistry libraries. Use a wrapper directly, send a collection to a batch API, or opt into a patch for code that already imports an upstream library. Rust kernels run through PyO3. Several integrations improve Python code by caching lookups or reusing existing compiled routines.

## Start with a result you can check

Compute average formula masses in Da, then batch-encode water and ethanol from SMILES. The invalid SMILES exercises a separate result for each input.

| Input | Operation | Expected |
| --- | --- | --- |
| `H2O`, `CO2`, `C6H12O6` | Average formula mass | About 18.015, 44.010, 180.156 Da |
| `O`, `CCO`, `C(` | SMILES → SELFIES with `errors="none"` | `["[O]", "[C][C][O]", None]` |

### Install from source

The manifests declare **0.1.0**. The public repository had no release tags or GitHub Releases and the package names in this repository had no public PyPI listings as checked on **2026-12-10**. Build from a Git checkout. For repeatable environments, record the checkout commit along with your Python dependencies.

Use Rust **1.85 or newer**, Cargo, a C toolchain/linker, and **CPython 3.10 or newer** for the native extension. The example below uses **CPython 3.12 or 3.13** because `molmass==2026.11.1` requires 3.12 or later. The broader upstream parity suite uses **CPython 3.13**. Individual upstream libraries impose their own version requirements.

```bash
git clone https://github.com/FelixJiashengFu/chem-rs.git
cd chem-rs
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install . molmass==2026.11.1 selfies==2.2.0
```

On Windows PowerShell, create the environment with `py -3.13 -m venv .venv` and activate it with `.venv\Scripts\Activate.ps1`. Install the native build tools for your Rust target. The project builds a wheel locally for installation above. Its extension uses the CPython 3.10 stable ABI.

```python
import numpy as np
from chem_rs import molmass, selfies

masses = molmass.batch_mass(["H2O", "CO2", "C6H12O6"])
np.testing.assert_allclose(masses, [18.015, 44.010, 180.156], atol=0.01)
print(np.round(masses, 3))

encoded = selfies.encoder_batch(["O", "CCO", "C("], errors="none")
assert encoded == ["[O]", "[C][C][O]", None]
print(encoded)
```

For an editable checkout, run `python -m pip install 'maturin>=1.9,<2'` and `maturin develop --release --locked` inside the active environment. Rebuild after changing Rust. Install the upstream package for each wrapper you use. The standalone `chem_rs.numpress` codec needs no upstream Numpress package.

## Choose an integration mode

| Mode | When to use it | Example |
| --- | --- | --- |
| Direct import | Change the code that owns the computation | `from chem_rs.molmass import Formula` |
| Batch function | Process many inputs together and amortize Python calls | `molmass.batch_mass(formulas)` |
| Opt-in patch | Accelerate selected functions called internally by an upstream library | `chem_rs.pymbar.install()` |
| Themed namespace | Group wrappers used by a materials, spectra, or geometry project | `from cryst_rs import pymatgen` |
| Independent package | Use the ASE EMT, PROPKA, or RamPy ports | [Copyleft packages](#copyleft-packages) |

Patches affect the current Python process. Use a fresh process or install before downstream imports when callers bind the original functions at import time. When a wrapper exposes `install()` and `uninstall()`, pair them with `try/finally` for a temporary patch. A symbol already copied by a `from … import …` statement can retain its earlier binding.

The user guide includes runnable checks for [circuit sweeps](docs/USER-GUIDE.md#sweep-an-equivalent-circuit), [spectral baselines](docs/USER-GUIDE.md#correct-a-spectral-baseline), [Numpress](docs/USER-GUIDE.md#encode-and-decode-ms-numpress-arrays), [NMR transitions](docs/USER-GUIDE.md#simulate-nmr-transitions), [diffraction](docs/USER-GUIDE.md#compare-a-diffraction-calculation-before-and-after-a-hook) and [time-series analysis](docs/USER-GUIDE.md#subsample-equilibrated-time-series-data).

### Which paths are covered?

The historical catalogue contains **198** projects. The **57 Tier A entries** were candidates for focused profiling or feasibility review. Their recorded outcomes are **17 Rust-backed upstream integrations in the main package, 3 in separate copyleft packages, 5 Python optimizations, 1 indirect integration, and 31 other triage entries**. The catalogue includes unbuildable projects and qualitative decisions alongside timed workloads. [All 198 entries and tier definitions](docs/LIBRARIES.md)

| Area | Upstream / module | Accelerated path |
| --- | --- | --- |
| Formula | chemformula · `chem_rs.chemformula` | Formula preparation and element counts |
| Formula | chemlib · `chem_rs.chemlib` | Parsing and batched molar masses, with cached element lookups |
| Formula | molmass · `chem_rs.molmass` | Parsing, masses, composition and isotope spectra |
| Formula | periodictable · `chem_rs.periodictable` | Compound formula grammar |
| Formula | PyValem · `chem_rs.pyvalem` | Formula parsing and attributes, batch parsing and masses |
| Notation | PySMILES · `chem_rs.pysmiles` | Selected aromaticity and graph algorithms for SMILES reading |
| Notation | SELFIES · `chem_rs.selfies` | Encoding, decoding and batch label or one-hot conversions |
| Spectra | chemotools · `chem_rs.chemotools` | AsLS, AirPLS, ArPLS and Whittaker smoothing |
| Spectra | matchms · `chem_rs.matchms` | Greedy cosine and modified cosine, including all-pairs scoring |
| Spectra | nmrsim · `chem_rs.nmrsim` | Second-order spin systems and batched calculations |
| Mass spectrometry | pymzML · `chem_rs.pymzml`, `chem_rs.numpress` | Linear, PIC and SLOF compression codecs |
| Proteomics | Pyteomics · `chem_rs.pyteomics` | Selected peptide masses, fragments, charge, pI and retention scores |
| Electrochemistry | impedance.py · `chem_rs.impedance` | Circuit evaluation and parameter sweeps for supported circuits |
| Geometry | MORFEUS · `chem_rs.morfeus` | SASA, buried volume, internal cone angle and solid angle |
| Geometry | xyz2graph · `chem_rs.xyz2graph` | XYZ bond detection with a spatial cell list |
| Materials | JARVIS-Tools · `chem_rs.jarvis` | Neighbour and angular distributions used in CFID |
| Free energy | PyMBAR · `chem_rs.pymbar` | Selected timeseries methods for inefficiency, equilibration and subsampling |
| Units and elements | Pint · `chem_rs.pint`, mendeleev · `chem_rs.mendeleev` | Python optimizations for repeated unit conversions and element lookups |
| Materials | matminer · `chem_rs.matminer`, pymatgen · `chem_rs.pymatgen` | Python optimizations for RDF/PRDF and diffraction reflection families |
| Biomolecules | ProLIF · `chem_rs.prolif` | Python fast path for van der Waals contact distances |
| Free energy | alchemlyb | Indirectly uses patched PyMBAR timeseries functions when imported in the appropriate order |
| Copyleft | ASE, PROPKA, RamPy | Selected kernels in the [independent packages](#copyleft-packages) |

This table describes functions and hot paths. Compatibility is assessed per function, input and dependency version. Some wrappers delegate unsupported inputs to upstream. The tests compare public outputs, exceptions and ordering where relevant, and use case-specific numerical tolerances for floating-point results. The targeted upstream versions are in [the parity requirements](tests/requirements-parity.txt) and [the isolated xyz2graph requirements](tests/requirements-xyz2graph.txt).

### Standalone analysis tools

These tools use NumPy and work directly on measurements or simulation outputs. They need no additional upstream package.

| Module | Operations | Walkthrough |
| --- | --- | --- |
| `chem_rs.diffraction` | Convert between 2θ in degrees and crystal plane spacing using Bragg's law. | [Diffraction peak conversion](docs/USER-GUIDE.md#convert-diffraction-peak-angles-and-spacings) |
| `chem_rs.spectra` | Normalize one spectrum or a batch by peak height or signed area. Integrate a window with optional linear background subtraction. | [Spectral normalization and integration](docs/USER-GUIDE.md#normalize-and-integrate-spectra) |

### Themed packages

These are Python distributions that depend on the main package and alias the same wrapper modules. Install from the repository root.

| Package / import | Wrapper modules |
| --- | --- |
| [cryst-rs](packages/cryst-rs) / `cryst_rs` | `jarvis`, `matminer`, `pymatgen` |
| [spectra-rs](packages/spectra-rs) / `spectra_rs` | `chemotools`, `impedance`, `matchms`, `nmrsim`, `numpress`, `pymzml`, `pyteomics` |
| [qc-rs](packages/qc-rs) / `qc_rs` | `morfeus`, `xyz2graph` |

```bash
python -m pip install . ./packages/cryst-rs pymatgen
```

```python
from chem_rs import pymatgen
import cryst_rs

assert cryst_rs.pymatgen is pymatgen
installed = cryst_rs.install_all()
try:
    print(installed)
finally:
    cryst_rs.uninstall_all()
```

Group installation acts on installed upstreams that expose patch hooks. An absent upstream is skipped. A broken upstream import is reported. Choose either group or module patch controls for a given shim in one process, because both manipulate the same upstream attributes. `matchms` and `numpress` in the spectra namespace are used via direct calls.

### Copyleft packages

| Package | Licence | Ported code |
| --- | --- | --- |
| [chem-rs-lgpl](copyleft/README.md) | LGPL-2.1-only | ASE EMT energies, forces and stress, and PROPKA desolvation and backbone candidate search |
| [chem-rs-gpl](copyleft/gpl/README.md) | GPL-2.0-only | RamPy ALS, arPLS, drPLS and Whittaker baseline paths |

Each has its own source build and tests. They are independent of the main wheel and carry their own licence and attribution. To install either with its upstreams from the root of the repository, use `python -m pip install './copyleft[ase,propka]'` or `python -m pip install './copyleft/gpl[rampy]'`. Follow the package guides for patch entry points.

### Experimental model integration

The tree also contains `chem_rs.msp`. Its offline helpers and optional model backend have different dependencies and verification paths. The source distribution does not contain external adapters, base model weights or release datasets. The default suite exercises offline logic. End-to-end model output and external-data results require separate evidence. [Tests](tests/test_msp.py) · [Third-party terms](THIRD_PARTY_NOTICES.md)

## How the code is organized

```mermaid
flowchart LR
    User["Python caller"] --> API["chem_rs wrappers"]
    Themes["Themed namespaces"] --> API
    API -->|"supported inputs"| Core["chem_rs._core · PyO3"]
    Core --> Kernels["Rust crates · Rayon on selected batches"]
    API -->|"reuse or fallback where implemented"| Upstream["Upstream Python packages"]
    API -.->|"explicit install()"| Upstream
    Separate["LGPL and GPL distributions"] --> Own["Separate Rust workspaces and extensions"]
```

| Path | Responsibility |
| --- | --- |
| [`python/chem_rs/`](python/chem_rs) | Python argument handling, wrappers, patch hooks and extra APIs |
| [`python/src/`](python/src) | PyO3 bindings, NumPy data conversion and native error translation |
| [`crates/`](crates) | Rust kernels and shared numerical routines |
| [`packages/`](packages) | Lightweight themed namespaces |
| [`copyleft/`](copyleft) | Independent LGPL and GPL Python/Rust builds |
| [`tests/`](tests) | Differential tests, patch and packaging-facing checks |
| [`bench/`](bench) | Timing scripts and archived measurements |

## Performance and reproducibility

These measurements were recorded on **2026-12-10** using a release-mode development wheel on Linux x86-64 with CPython 3.13.18. The main benchmark covered 39 cases with three rounds each. Other verification jobs shared the machine, and timings can change with versions, hardware and thread counts.

| Workload | Upstream | chem-rs direct | chem-rs batch |
| --- | ---: | ---: | ---: |
| Encode 1,000 SMILES to SELFIES | 200 ms | 6.63 ms | 2.86 ms |
| Compute masses for 998 formulas | 25.1 ms | 4.29 ms | 1.99 ms |
| Evaluate 2,000 impedance parameter sets at 70 frequencies | 1.61 s | 187 ms | 6.48 ms |
| Read XYZ and detect bonds for 5,000 atoms, separate environment | 947 ms | 43.4 ms | — |

Use the benchmark guide to select comparable cases, record environment versions and repeat measurements. Some gains come from doing less Python work. Batch results include both different call overhead and, on some paths, parallel execution. The 100,000-atom XYZ case contains a chem-rs timing and a calculated upstream allocation estimate. [Benchmark guide](docs/BENCHMARKS.md) · [December results](bench/RESULTS-2026-12-10.md) · [November results](bench/RESULTS.md)

## Verify and contribute

Use a dedicated CPython 3.13 environment for comparative checks. `xyz2graph` and `matchms` require incompatible NetworkX ranges, so run their checks in separate environments.

```bash
cargo test --workspace --locked
python -m pip install . pytest -r tests/requirements-parity.txt
python -m pip check
python -m pytest tests --ignore=tests/test_xyz2graph.py -ra

python3.13 -m venv .venv-xyz
.venv-xyz/bin/python -m pip install . pytest -r tests/requirements-xyz2graph.txt
.venv-xyz/bin/python -m pytest tests/test_xyz2graph.py -ra
```

When reporting a mismatch, include the Git commit, Python and upstream versions, a small input, and outputs from both APIs. For a regression, add a comparison to the smallest relevant test or a Rust unit test if the issue originates in a kernel. The CI workflow exercises the locked Rust workspace, wheel creation from an sdist, and both parity environments. [Workflow](.github/workflows/ci.yml) · [Issues](https://github.com/FelixJiashengFu/chem-rs/issues)

## Licence and credits

Project code uses the [MIT](LICENSE-MIT) and [Apache 2.0](LICENSE-APACHE) licences as specified by the relevant crate or file. Ported components retain their upstream terms. See the [third-party notices](THIRD_PARTY_NOTICES.md) and the independent copyleft package licences.

Maintained by [Fe (@FelixJiashengFu)](https://github.com/FelixJiashengFu) and [contributors](CONTRIBUTORS.md). The companion project [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) focuses on thermodynamics and kinetics.
