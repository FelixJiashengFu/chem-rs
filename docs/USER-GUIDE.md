# chem-rs user guide

**English** · [简体中文](USER-GUIDE.zh-CN.md) · [Project overview](../README.md)

Each workflow below runs on local, in-memory inputs. The package commands give versions for the comparison environment, which uses Python 3.13. Run each Python block in a fresh process after installing the dependencies listed for it. [Library catalogue](LIBRARIES.md)

## Install from a checkout

From the repository root, create an isolated environment with Python 3.10 or later and make a Rust toolchain available on `PATH`. The declared Rust requirement is in the workspace manifest. Individual upstream packages can have a higher Python minimum. [Python package metadata](../pyproject.toml) · [Rust workspace](../Cargo.toml)

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
python -c "import chem_rs; print(chem_rs.__version__)"
```

On Windows PowerShell, activate with `./.venv/Scripts/Activate.ps1`. To install on an offline machine, build a wheel in a compatible environment and bring along wheels for its dependencies.

```bash
python -m pip install maturin
python -m maturin build --release --locked --out dist
```

To choose an integration, install its upstream Python package as well. A fresh `chem-rs` installation includes the Rust extension and declares NumPy. The standalone MS-Numpress workflow below uses only those two layers. The `chem_rs.<library>` facades often import upstream classes, validators, data tables, and fallback implementations. For example, `chem_rs.molmass` uses the `molmass` distribution and `chem_rs.impedance` uses the `impedance` distribution.

## Choose how to integrate

| Integration | When to use it | Example |
| --- | --- | --- |
| Import a facade | You control the call site and want an upstream-compatible class or function. | `from chem_rs.molmass import Formula` |
| Call a batch function | You can group inputs and keep the outputs in a list or NumPy array. | `molmass.batch_mass(formulas)` |
| Patch the upstream package | An existing workflow uses an upstream entry point that an available `install()` hook covers. | `chem_rs.pymatgen.install()` before calling `XRDCalculator` |

An `install()` hook changes selected attributes in the current Python process. Code that already copied an affected attribute with `from package import name` can still hold its earlier binding. Enable hooks during application startup before creating worker threads or importing consumers that cache those names. For a temporary comparison, use `try/finally` with the matching `uninstall()` as shown in the diffraction workflow.

Store input identifiers alongside batch outputs so that row positions remain meaningful. For large workloads, select a batch size that fits your memory and time both the single-call and batch paths.

### Enable multiple hooks from a themed package

The source-installable `spectra-rs`, `cryst-rs`, and `qc-rs` packages group the same `chem_rs` facades by field. Install the needed upstream packages, then use `install_all()` to apply the available hooks and see the active names. The command below installs the core, the spectroscopy group, and one upstream target from a checkout.

```bash
python -m pip install . ./packages/spectra-rs "impedance==1.7.1"
```

```python
import spectra_rs
from impedance.models.circuits import fitting
from spectra_rs import impedance

original = fitting.wrapCircuit
active = spectra_rs.install_all()
try:
    assert "impedance" in active
    assert fitting.wrapCircuit is impedance.wrapCircuit
finally:
    spectra_rs.uninstall_all()
assert fitting.wrapCircuit is original
```

The active names depend on which upstream distributions are installed. A missing primary upstream is skipped. Other import errors are reported during preflight. Choose either an individual hook or its theme group to manage the lifecycle of a particular patch. [Themed packages](../packages/) · [Group tests](../tests/test_patch_group.py)

## Average and monoisotopic masses

```bash
python -m pip install "molmass==2026.11.1"
```

Use a `Formula` for a single composition or `batch_mass` for a list of known formulas. Average mass uses the atomic-weight table. Monoisotopic mass uses the most abundant isotope for each element unless the formula explicitly selects an isotope. The example uses neutral compounds. Their numerical masses in Da correspond to their molar masses in g/mol.

```python
import numpy as np
from chem_rs import molmass

formulas = ["H2O", "CO2", "C6H12O6"]
average = molmass.batch_mass(formulas)
monoisotopic = molmass.batch_mass(formulas, monoisotopic=True)

np.testing.assert_allclose(average, [18.0153, 44.0096, 180.156], rtol=0, atol=0.01)
np.testing.assert_allclose(monoisotopic, [18.010565, 43.989829, 180.063388],
                           rtol=0, atol=1e-6)
for formula, mass in zip(formulas, average):
    print(f"{formula:8s} {mass:9.3f}")

water = molmass.Formula("H2O")
print(water.composition())
```

The first three rows round to approximately 18.015, 44.010 and 180.156. Invalid inputs raise according to `molmass.Formula` semantics. Keep elemental counts, charge, and isotope labels if you export compositions to another package. [Wrapper and API](../python/chem_rs/molmass.py) · [Comparison tests](../tests/test_molmass.py)

## Batch SMILES to SELFIES

```bash
python -m pip install "selfies==2.2.0"
```

Use `errors="none"` to keep an output slot for malformed SMILES, then retain the original row identifier before decoding or creating token labels.

```python
from chem_rs import selfies

records = [("water", "O"), ("ethanol", "CCO"), ("bad-row", "C(")]
encoded = selfies.encoder_batch((smiles for _, smiles in records), errors="none")
assert encoded == ["[O]", "[C][C][O]", None]

valid = [(key, value) for (key, _), value in zip(records, encoded) if value is not None]
decoded = selfies.decoder_batch(value for _, value in valid)
assert list(zip((key for key, _ in valid), decoded)) == [
    ("water", "O"),
    ("ethanol", "CCO"),
]

vocabulary = {"[nop]": 0, "[C]": 1, "[O]": 2}
labels = selfies.batch_selfies_to_labels(
    [value for _, value in valid], vocabulary, pad_to_len=3
)
assert labels.tolist() == [[2, 0, 0], [1, 1, 2]]
```

The default `errors="raise"` is suitable for validated datasets where malformed records should stop the job. Persist the token vocabulary and semantic-constraint preset with the dataset. The examples use the default preset in a fresh process. [Wrapper and API](../python/chem_rs/selfies.py) · [Comparison tests](../tests/test_selfies.py)

## Reuse a unit conversion

```bash
python -m pip install "Pint==0.24.4"
```

Build the converter once and pass it plain magnitudes. Multiplicative conversions reuse Pint's conversion factor. Offset conversions such as degrees Celsius to kelvin delegate to the registry.

```python
import numpy as np
import pint as upstream
from chem_rs import pint

registry = upstream.UnitRegistry()
kj_to_kcal = pint.converter("kJ/mol", "kcal/mol", ureg=registry)
kelvin = pint.converter("degC", "K", ureg=registry)

np.testing.assert_allclose(kj_to_kcal(np.array([0.0, 4.184, 8.368])),
                           [0.0, 1.0, 2.0])
assert kelvin(25.0) == 298.15
```

The resulting values are magnitudes in the destination units. Pin the same registry configuration when reproducing calculations that use custom units. [Wrapper and API](../python/chem_rs/pint.py) · [Comparison tests](../tests/test_mendeleev_pint.py)

## Sweep an equivalent circuit

```bash
python -m pip install "impedance==1.7.1"
```

Create one parameter row per trial and one shared frequency axis in Hz. For a resistor in series with a capacitor, the real part is resistance and the imaginary part is `-1 / (2π f C)`.

```python
import numpy as np
from chem_rs import impedance

f_hz = np.array([10.0, 100.0, 1000.0])
params = np.array([[10.0, 1e-5], [20.0, 2e-5]])  # ohms, farads
z = impedance.simulate("R0-C0", params, f_hz)
assert z.shape == (2, 3)

expected = params[:, :1] - 1j / (2 * np.pi * f_hz * params[:, 1:])
np.testing.assert_allclose(z, expected, rtol=1e-12)
print(np.round(z[0], 3))
```

The first result is approximately `[10.-1591.549j, 10.-159.155j, 10.-15.915j]` in ohms. Use `circuit_fit` for parameter fitting. The sweep function evaluates known parameter sets. [Wrapper and API](../python/chem_rs/impedance.py) · [Comparison tests](../tests/test_impedance.py)

## Normalize and integrate spectra

`chem_rs.spectra` uses NumPy and accepts one signal or a batch sharing the same strictly increasing axis. The sample dimension is last. `normalize_intensity` divides by the largest absolute peak by default. Use `method="area"` and supply `x` to divide by the signed trapezoidal area. A zero normalization scale raises `ValueError`.

`integrate_intensity` accepts a whole spectrum or a window within the sampled axis. It linearly interpolates signal values at window endpoints. For a local background correction, `baseline="linear"` subtracts the line joining the two endpoint values. Area has units of intensity times the supplied axis unit.

```python
import numpy as np
from chem_rs import spectra

wavelength_nm = [400, 410, 420]
signal = [2, 5, 2]
unit_area = spectra.normalize_intensity(signal, method="area", x=wavelength_nm)
np.testing.assert_allclose(spectra.integrate_intensity(wavelength_nm, unit_area), 1.0)
area = spectra.integrate_intensity(wavelength_nm, signal, bounds=(405, 415), baseline="linear")
np.testing.assert_allclose(area, 7.5)
```

## Correct a spectral baseline

```bash
python -m pip install "chemotools==0.5.0"
```

Arrange one spectrum per row and one regularly sampled coordinate per column. This example creates two spectra with different peak heights on a sloping background and compares the banded asymmetric least-squares result with the upstream estimator.

```python
import numpy as np
from chemotools.baseline import AsLs as UpstreamAsLs
from chem_rs.chemotools import AsLs

x = np.linspace(0, 1, 256)
peak = np.exp(-((x - 0.4) / 0.035)**2)
background = 0.25 + 0.15 * x
spectra = np.stack([background + peak, background + 0.6 * peak])

kwargs = dict(lam=1e4, penalty=0.01, solver_type="banded")
corrected = AsLs(**kwargs).fit_transform(spectra)
reference = UpstreamAsLs(**kwargs).fit_transform(spectra)
assert corrected.shape == (2, 256)
np.testing.assert_allclose(corrected, reference, rtol=0, atol=1e-8)
assert np.argmax(corrected[0]) == np.argmax(peak)
```

In a train/test pipeline, fit the estimator on the training rows and call `transform` on new rows measured on the same grid. Save the original axis separately. For scientific interpretation, inspect how parameter choices affect broad peaks and weak features. [Wrapper and API](../python/chem_rs/chemotools.py) · [Comparison tests](../tests/test_chemotools.py)

## Compare spectra by matched peaks

```bash
python -m pip install "matchms==1.0.0"
```

Build spectra from sorted m/z arrays with corresponding intensities. This example compares two identical intensity profiles with small m/z shifts and checks the matched-peak count.

```python
import numpy as np
from matchms import Spectrum
from chem_rs.matchms import CosineGreedy

intensities = np.array([1.0, 0.5, 0.25])
a = Spectrum(mz=np.array([50.0, 75.0, 100.0]), intensities=intensities,
             metadata={"precursor_mz": 150.0})
b = Spectrum(mz=np.array([50.01, 75.01, 100.01]), intensities=intensities,
             metadata={"precursor_mz": 150.0})

metric = CosineGreedy(tolerance=0.02, mz_power=0.0, intensity_power=1.0)
scores = metric.matrix([a, b], progress_bar=False)
np.testing.assert_array_equal(scores.to_array("matches"), [[3, 3], [3, 3]])
np.testing.assert_allclose(scores.to_array("score"), np.ones((2, 2)), atol=1e-12)
```

Select a tolerance that reflects your instrument and preprocessing. With two lists, `matrix(references, queries)` returns a rectangular result. The dense output scales with the product of both list lengths. [Wrapper and API](../python/chem_rs/matchms.py) · [Comparison tests](../tests/test_matchms.py)

## Calculate peptide masses and theoretical fragments

```bash
python -m pip install "pyteomics==5.0.2"
```

The two dipeptides AG and GA contain the same residues and have the same neutral mass. Their b and y fragment series encode the residue order. Pass `charge` when the output should be an ion's m/z.

```python
import numpy as np
from chem_rs.pyteomics import calculate_mass_batch, fragment_series

peptides = ["AG", "GA", "GG"]
neutral = calculate_mass_batch(peptides)
singly_protonated = calculate_mass_batch(peptides, charge=1)
np.testing.assert_allclose(neutral, [146.069142, 146.069142, 132.053492],
                           rtol=0, atol=1e-6)
np.testing.assert_allclose(singly_protonated, [147.076419, 147.076419, 133.060769],
                           rtol=0, atol=1e-6)

ag = fragment_series("AG", ion_types=("b", "y"), maxcharge=1)
ga = fragment_series("GA", ion_types=("b", "y"), maxcharge=1)
assert ag["b"]["b1+"] > ga["b"]["b1+"]
assert ag["y"]["y1+"] < ga["y"]["y1+"]
```

Keep the charge, fragment series, residue mass table and modification notation with any exported theoretical spectrum. This example uses the default mass table and unmodified sequences. [Wrapper and API](../python/chem_rs/pyteomics.py) · [Comparison tests](../tests/test_pyteomics.py)

## Encode and decode MS-Numpress arrays

This workflow uses the base `chem-rs` installation. Linear prediction stores smoothly changing values such as an m/z axis with fixed-point quantization. Use PIC for nonnegative integer counts within its representable range.

```python
import numpy as np
from chem_rs import numpress

mz = np.array([100.0, 100.125, 100.25, 100.375])
payload = numpress.encode_linear(mz)
assert payload.dtype == np.uint8
np.testing.assert_allclose(numpress.decode_linear(payload.tobytes()), mz,
                           rtol=0, atol=1e-6)

counts = [0, 0, 5, 12, 0, 100]
np.testing.assert_array_equal(numpress.decode_pic(numpress.encode_pic(counts)), counts)
```

To use the Rust codec with mzML, install `pymzml` and call `chem_rs.pymzml.install()` before opening a fixture or input file with `pymzml.run.Reader`. The codec hook handles Numpress arrays while the reader still handles XML, base64, and file navigation. [Codec wrapper](../python/chem_rs/numpress.py) · [pymzML adapter](../python/chem_rs/pymzml.py) · [Round-trip and mzML tests](../tests/test_numpress.py)

## Simulate NMR transitions

```bash
python -m pip install "nmrsim==0.7.1"
```

Supply frequency offsets and an n × n coupling matrix in Hz for each spin system. An uncoupled pair produces coincident transitions at the input frequencies. A two-spin pair with scalar coupling splits each of those resonances.

```python
import numpy as np
from chem_rs.nmrsim import qm_spinsystem_batch

v = [100.0, 200.0]
uncoupled = [[0.0, 0.0], [0.0, 0.0]]
coupled = [[0.0, 7.0], [7.0, 0.0]]
a, b = qm_spinsystem_batch([(v, uncoupled), (v, coupled)])
frequencies, intensities = np.asarray(a).T
positions, groups = np.unique(frequencies, return_inverse=True)
np.testing.assert_allclose(positions, [100.0, 200.0], rtol=0, atol=1e-9)
np.testing.assert_allclose(np.bincount(groups, weights=intensities), [1.0, 1.0],
                           rtol=0, atol=1e-9)
assert len(b) == 4
assert abs(sum(intensity for _, intensity in b) - 2.0) < 1e-9
```

The function returns discrete transitions as (frequency, intensity) pairs by default. Apply a linewidth model separately for plotting. With coincident frequencies, compare combined intensity rather than the split between lines. [Wrapper and API](../python/chem_rs/nmrsim.py) · [Comparison tests](../tests/test_nmrsim.py)

## Check solvent-accessible surface area

```bash
python -m pip install "morfeus-ml==0.8.0"
```

Place two equal-radius atoms at specified Cartesian coordinates in ångströms. With sufficient separation, the solvent-accessible surface area is the sum of two spheres with radius equal to the atomic radius plus the probe radius. Bringing the atoms together partially occludes both surfaces.

```python
import numpy as np
from chem_rs.morfeus import SASA

radius = 1.7
probe = 1.4
elements = ["C", "C"]
settings = dict(radii=[radius, radius], probe_radius=probe)
far = SASA(elements, [[0, 0, 0], [12, 0, 0]], **settings)
near = SASA(elements, [[0, 0, 0], [3, 0, 0]], **settings)

np.testing.assert_allclose(far.area, 8 * np.pi * (radius + probe)**2, rtol=1e-12)
assert 0 < near.area < far.area
np.testing.assert_allclose(sum(near.atom_areas.values()), near.area, rtol=1e-12)
print(f"{far.area:.2f} → {near.area:.2f} square angstroms")
```

This geometric check gives about 241.53 Å² for the separated pair and 179.16 Å² for the closer pair with the indicated MORFEUS version. Computed areas in a molecular structure depend on its coordinates, radii, probe and surface sampling density. [Wrapper and API](../python/chem_rs/morfeus.py) · [Comparison tests](../tests/test_morfeus.py)

## Convert diffraction peak angles and spacings

`chem_rs.diffraction` applies Bragg's law, `nλ = 2d sin(θ)`, to measured or simulated peak positions. Supply **2θ in degrees** and use the same unit for the wavelength and plane spacing. For example, a wavelength in ångströms gives a spacing in ångströms. The default reflection order is 1. NumPy broadcasting allows one or more wavelengths or peak angles in a call.

```python
import numpy as np
from chem_rs import diffraction

angles = np.array([30.0, 60.0])
spacings = diffraction.d_spacing(angles, wavelength=1.54)
np.testing.assert_allclose(spacings, [2.9750515, 1.54], atol=1e-7)
np.testing.assert_allclose(diffraction.two_theta(spacings, wavelength=1.54), angles)
```

This conversion uses the wavelength and reflection order you supply. Crystal indexing and simulated peak intensities are separate calculations. [IUCr reference](https://dictionary.iucr.org/Bragg%27s_law)

## Compare a diffraction calculation before and after a hook

```bash
python -m pip install "pymatgen==2026.10.24"
```

Create an ideal rock-salt structure from fractional coordinates and calculate a powder pattern using the same settings each time. The hook accelerates grouping of equivalent Miller-index families.

```python
import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Lattice, Structure
from chem_rs import pymatgen as fast

nacl = Structure.from_spacegroup(
    "Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]]
)
calculator = XRDCalculator(wavelength="CuKa")
reference = calculator.get_pattern(nacl)
fast.install()
try:
    result = calculator.get_pattern(nacl)
finally:
    fast.uninstall()

assert len(result.x) > 0
np.testing.assert_array_equal(result.x, reference.x)
np.testing.assert_array_equal(result.y, reference.y)
assert result.hkls == reference.hkls
print(np.round(result.x[:2], 2))
```

The first two 2θ positions are about 27.39° and 31.73° for these inputs. The idealized pattern is useful as a sanity check. Instrument broadening and experimental background are separate effects. [Wrapper and API](../python/chem_rs/pymatgen.py) · [Comparison tests](../tests/test_pymatgen_matminer.py)

## Subsample equilibrated time-series data

```bash
python -m pip install "pymbar==4.0.3"
```

Use `detect_equilibration` to estimate a start index and statistical inefficiency, then subsample only the retained tail. `subsample_correlated_data` returns indices relative to the array it receives.

```python
import numpy as np
from pymbar import timeseries
from chem_rs import pymbar

rng = np.random.default_rng(11)
trace = np.r_[np.linspace(6.0, 0.0, 80), rng.normal(size=320)]
start, g, effective = pymbar.detect_equilibration(trace, nskip=5)
assert (start, g, effective) == timeseries.detect_equilibration(trace, nskip=5)

relative = pymbar.subsample_correlated_data(trace[start:], g=float(g))
frames = start + np.asarray(relative)
assert len(frames) > 0
assert frames[0] == start and frames[-1] < len(trace)
print(f"start={start}, g={g:.3f}, kept={len(frames)}")
```

This fixture yields a start index of 70 and 330 retained frames in the comparison environment. Keep the original trajectory and the settings used for selection. The detector estimates equilibration from the supplied observable. Repeat on observables relevant to the analysis. This acceleration covers PyMBAR time-series methods, including supported alchemlyb call sites through `pymbar.install()`. [Wrapper and API](../python/chem_rs/pymbar.py) · [Comparison tests](../tests/test_pymbar.py)

## Troubleshoot and reproduce

| Symptom | How to check it |
| --- | --- |
| An upstream import is missing | Run `python -m pip show <distribution>` in the runtime environment. PyPI names and import names sometimes differ, such as `jarvis-tools` and `jarvis`. |
| `chem_rs._core` cannot be imported | Check `python -m pip show chem-rs` and install from the checkout or a matching wheel. Adding the `python/` source tree to `PYTHONPATH` alone leaves the native extension unbuilt. |
| Building succeeds in one shell only | Check `python -m pip --version`, `rustc --version`, and `cargo --version` in both shells. The interpreter running your job needs the installed extension. |
| A patched caller still behaves as before | Apply the hook before the caller imports the patched symbol. Restart the notebook kernel or worker process to clear earlier bindings. |
| A parity test is skipped | Review `pytest -ra` for the missing dependency. Install the upstream version for that test and rerun the file. Keep a separate environment for conflicting dependencies. |
| Batch output uses too much memory | Split by inputs and preserve output order. For a dense pairwise score matrix, use smaller rectangles rather than building the full matrix. |
| Batch performance changes between runs | Record the CPU, Python, NumPy, upstream versions, worker count, and input size. Set `RAYON_NUM_THREADS` before launching Python if you need to fix the Rust thread pool size. Warm up upstream JIT paths before comparing steady-state timings. |

Run a focused parity check after installing the indicated upstream dependency and `pytest`. For example, use `python -m pytest -ra tests/test_impedance.py` for circuits. The benchmark scripts and captured historical numbers live in [bench/](../bench/). When reporting an issue, include the import path, input shapes and dtypes, package versions, a minimal input, and the corresponding upstream result where available.
