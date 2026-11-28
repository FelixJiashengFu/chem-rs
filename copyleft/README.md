# chem-rs-lgpl

**Rust ports of LGPL-licensed chemistry code: ASE's EMT calculator and PROPKA's quadratic loops.**<br>
**LGPL 许可化学代码的 Rust 移植：ASE 的 EMT 计算器与 PROPKA 的平方复杂度循环。**

Part of [chem-rs](../README.md). This package is licensed **LGPL-2.1-only** because the code it ports is (ASE is LGPL-2.1-or-later, PROPKA LGPL-2.1; the full text is in `LICENSE`); it
is kept out of the main `chem-rs` wheel so that one stays MIT/Apache-2.0. `chem-rs` does not depend on it.<br>
属于 chem-rs 项目。被移植的代码是 LGPL，所以本包也以 **LGPL-2.1-only** 发布（ASE 是 LGPL-2.1-or-later，PROPKA 是 LGPL-2.1；全文见 `LICENSE`）；它独立于 `chem-rs` 主 wheel，主 wheel 保持 MIT/Apache-2.0，且不依赖本包。

| Module 模块 | Upstream 上游 | What runs in Rust | Rust 中运行的部分 | Results 结果 | Speed-up 加速 |
|---|---|---|---|---|---:|
| `chem_rs_lgpl.ase` | [ASE](https://gitlab.com/ase/ase) 3.29 `EMT` | periodic-image cell-list neighbour search and both EMT passes (energies, forces, stress) | 周期镜像格子链表邻居搜索与 EMT 两遍计算（能量、力、应力） | to 1e-13 (NumPy's SIMD `exp` is not reproduced bit for bit) / 误差 1e-13 | 7–13× per MD step |
| `chem_rs_lgpl.propka` | [PROPKA](https://github.com/jensengroup/propka) 3.5 | `radial_volume_desolvation` over all heavy atoms; ruling out backbone groups beyond every hydrogen-bond cutoff | 遍历所有重原子的去溶剂化项；排除超出所有氢键截断的骨架基团 | identical pKa values and determinants / pKa 与各项贡献完全一致 | 2–4× per protein |

```python
from chem_rs_lgpl import ase, propka
ase.install()      # ase.calculators.emt.EMT is now the Rust one / 之后 EMT 即为 Rust 版
propka.install()   # propka.run.single(...) uses the Rust loops / propka.run.single 使用 Rust 循环
```

Benchmarks (4-core x86-64 VM, Python 3.13; `bench/bench_emt.py`, `bench/bench_propka.py`):

| Case | Size | Upstream | chem-rs-lgpl | Speed-up |
|---|---|---:|---:|---:|
| ASE EMT forces + stress per MD step | 108 Cu atoms | 9.13 ms | 1.26 ms | 7× |
| ASE EMT forces + stress per MD step | 2,048 Cu atoms | 154 ms | 14.9 ms | 10× |
| ASE EMT forces + stress per MD step | 16,384 Cu atoms | 1.33 s | 106 ms | 13× |
| PROPKA `run.single` (1ia1) | 3,243 atoms | 0.88 s | 0.21 s | 4.1× |
| PROPKA `run.single` (1of6) | 20,912 atoms | 30.8 s | 7.08 s | 4.4× |

Tests (`tests/`): EMT against ASE for all 11 parameterised elements, alloys, primitive and triclinic cells, slabs,
clusters without a cell, atoms outside the cell, `asap_cutoff`, MD steps with changing species, unsupported
elements; PROPKA against PROPKA on the PoseBusters and ProLIF example proteins (every group's pKa, buried
fraction, desolvation energy and determinant list, compared as exact floats). PROPKA on 1of6 (20,912 atoms) was
checked the same way.

Build: `pip install maturin && maturin develop --release` in this directory.
Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**.
