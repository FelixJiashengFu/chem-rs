# Reproducing chem-rs benchmarks

**English** · [中文说明](#中文复现说明) · [Library catalogue](LIBRARIES.md) · [November 2026 timings](../bench/RESULTS.md)

The runner compares selected operations on the same inputs. It reports the minimum elapsed wall time per implementation over three rounds by default, rotating the implementation order within each case. The output records package versions, Python, OS and architecture, available logical CPUs and selected thread environment variables. A CI job or another machine can produce different timings as CPU limits, BLAS, upstream versions and fallback selection vary.

## Main suite

Use CPython 3.13 and a Rust toolchain meeting the workspace minimum. The version pins for direct comparison dependencies live alongside the Python tests. The runner uses fixtures shared with the parity tests, so install `pytest` as well. Build a release-mode extension before measuring.

```bash
python3.13 -m venv .venv-bench
source .venv-bench/bin/activate
python -m pip install maturin pytest -r tests/requirements-parity.txt
maturin develop --release --locked

RAYON_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python bench/run_benchmarks.py --output /tmp/chem-rs-bench.md
```

The Markdown table is printed to stdout and saved to the supplied path. Omit `--output` to print only. Use `--rounds 1` to verify setup quickly. The benchmark uses seeded input generators and SMILES sampled from the RDKit wheel's bundled data. Where an upstream API rejects sampled inputs, the runner selects accepted inputs before timing and reports the size actually measured. Unexpected errors during timing stop the run.

### Measurements from the December 2026 audit

The main suite completed 39 cases on 2026-12-10 using a release-mode chem-rs 0.1.0 development build, CPython 3.13.18, NumPy 2.4.6 and SciPy 1.18.1 on Linux x86-64. The VM exposed five logical CPUs, with `RAYON_NUM_THREADS=4` and the OpenBLAS and OpenMP thread counts set to one. Other verification jobs ran on the same VM. These selected rows illustrate performance across different APIs and input sizes. [All 39 cases](../bench/RESULTS-2026-12-10.md)

| Case | Input | Upstream | chem-rs | chem-rs batch |
|---|---|---:|---:|---:|
| SELFIES encode | 1,000 SMILES | 200 ms | 6.63 ms | 2.86 ms |
| molmass average mass | 998 formulas | 25.1 ms | 4.29 ms | 1.99 ms |
| PyValem formula parse | 998 formulas | 304 ms | 5.79 ms | 5.83 ms |
| matchms modified cosine | 300 × 300 spectra | 3.46 s | 26.8 ms | – |
| nmrsim dense spin system | 8 spins | 602 ms | 6.86 ms | – |
| impedance parameter sweep | 2,000 sets × 70 frequencies | 1.61 s | 187 ms | 6.48 ms |
| pymbar equilibration detection | 20,000 samples | 2.40 s | 743 ms | – |

## XYZ bond detection

`xyz2graph` and `matchms` have conflicting NetworkX requirements, so use a fresh environment. The benchmark includes text parsing and construction of `MolGraph` results. The upstream comparison runs at 1,000 and 5,000 atoms. At 100,000 atoms only the chem-rs path is timed. The 240 GB figure estimates a single dense `100000 × 100000 × 3` array of `float64` displacements, using 8 bytes per element. Total peak memory depends on what other arrays are live.

```bash
python3.13 -m venv .venv-xyz-bench
source .venv-xyz-bench/bin/activate
python -m pip install maturin -r tests/requirements-xyz2graph.txt
maturin develop --release --locked
python bench/bench_xyz2graph.py
```

One Linux x86-64 Cloud run on 2026-12-10 used CPython 3.13.18, NumPy 2.1.3, `xyz2graph` 3.5.1 and a release-mode chem-rs 0.1.0 development build. The results are per-call wall times from this workload. The same environment passed the 15 xyz2graph parity tests. [XYZ comparisons](../tests/test_xyz2graph.py)

| Atoms | Upstream `read_xyz` | chem-rs `read_xyz` |
|---:|---:|---:|
| 1,000 | 77.2 ms | 17.4 ms |
| 5,000 | 947 ms | 43.4 ms |
| 100,000 | Untimed | 788 ms |

## How to read the timings

- **Batch** compares one chem-rs batch call with the upstream per-item workflow. This combines any improvements to the numerical kernel with work saved across the Python boundary and possible internal parallelism.
- **Warm `mendeleev` lookup** measures a populated process-local cache. Initial element loads still call upstream. **Pint** compares repeated `Quantity` construction and conversion with a callable that has already prepared its conversion.
- **Dense NMR** times upstream's dense eigensolver and the chem-rs backend using the same frequencies and couplings. Performance comparisons for the sparse upstream path would require a separate workload.
- **End-to-end Python operations** can include object construction and wrapper work. Use the parity tests to check numerical tolerances and API behavior independently of speed. [Compatibility evidence](LIBRARIES.md#compatibility-evidence--兼容性验证范围)

The separate copyleft distributions include their own workloads. Their individual READMEs describe the scope and point to the timing scripts. [ASE EMT and PROPKA](../copyleft/README.md) · [RamPy](../copyleft/gpl/README.md)

### Independent copyleft benchmarks

Separate Cloud runs on 2026-12-10 used CPython 3.12.14, NumPy 2.5.5, SciPy 1.18.1, four Rayon threads and one OpenBLAS thread.

| Operation | Input | Upstream | Rust-backed wrapper |
|---|---|---:|---:|
| ASE 3.30.0 EMT force and stress step | 2,048 Cu atoms | 237 ms | 24.7 ms |
| PROPKA 3.5.1 | 1ia1 structure | 660 ms | 200 ms |
| RamPy 0.6.4 ALS baseline | 2,000 samples | 52.1 ms | 0.662 ms |
| RamPy 0.6.4 Whittaker filter | 5,000 samples | 164 ms | 0.134 ms |

## 中文复现说明

主基准请使用 CPython 3.13、新建虚拟环境，并按上方命令安装对照依赖、编译 release 扩展。默认测三轮，轮换同一用例内的执行顺序，表格展示各实现的最短实测耗时。运行时可用 `--output` 保存报告，或用 `--rounds 1` 快速检查依赖是否齐全。报告记录包版本、系统、CPU 和线程设置。

批量列比较一次 chem-rs 批处理与上游逐条调用，综合体现数值内核、Python 调用开销和并行的影响。mendeleev 一行衡量预热后的缓存命中，Pint 一行衡量预先准备换算后的反复调用。`xyz2graph` 需使用独立环境，10 万原子档只实测 chem-rs。其 240 GB 数字来自一个稠密位移数组的理论大小。数值与 API 一致性检查见对照测试。 [验证范围](LIBRARIES.md#compatibility-evidence--兼容性验证范围)
