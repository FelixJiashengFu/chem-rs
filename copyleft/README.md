# chem-rs-lgpl

**Rust ports of LGPL-licensed chemistry code: ASE's EMT calculator and PROPKA's quadratic loops.**<br>
**LGPL 许可化学代码的 Rust 移植：ASE 的 EMT 计算器与 PROPKA 的平方复杂度循环。**

Part of [chem-rs](../README.md). This package is licensed **LGPL-2.1-only** because the code it ports is (ASE is LGPL-2.1-or-later, PROPKA LGPL-2.1; the full text is in `LICENSE`); it
is kept out of the main `chem-rs` wheel so that one stays MIT/Apache-2.0. `chem-rs` does not depend on it.<br>
属于 chem-rs 项目。被移植的代码是 LGPL，所以本包也以 **LGPL-2.1-only** 发布（ASE 是 LGPL-2.1-or-later，PROPKA 是 LGPL-2.1；全文见 `LICENSE`）；它独立于 `chem-rs` 主 wheel，主 wheel 保持 MIT/Apache-2.0，且不依赖本包。

| Module 模块 | Upstream 上游 | What runs in Rust | Rust 中运行的部分 | Results 结果 | Speed-up 加速 |
|---|---|---|---|---|---:|
| `chem_rs_lgpl.ase` | [ASE](https://gitlab.com/ase/ase) 3.29–3.30 `EMT` | periodic-image cell-list neighbour search and both EMT passes (energies, forces, stress) | 周期镜像格子链表邻居搜索与 EMT 两遍计算（能量、力、应力） | tested with numerical tolerances / 以数值容差比较 | 7–13× per MD step in the original benchmark |
| `chem_rs_lgpl.propka` | [PROPKA](https://github.com/jensengroup/propka) 3.5 | `radial_volume_desolvation` over all heavy atoms; ruling out backbone groups beyond every hydrogen-bond cutoff | 遍历所有重原子的去溶剂化项；排除超出所有氢键截断的骨架基团 | identical pKa values and determinants / pKa 与各项贡献完全一致 | 2–4× per protein |

## Install and use · 安装与使用

From the repository root in an activated virtual environment with Rust 1.85 or newer and Python 3.10 or newer. Select `ase`, `propka`, or both. Python 3.10 resolves ASE 3.29 because ASE 3.30 requires Python 3.11 or newer.

在仓库根目录的虚拟环境中运行，需 Rust 1.85+ 和 Python 3.10+。方括号内可以只选 `ase` 或 `propka`。Python 3.10 会解析到 ASE 3.29。

```sh
python -m pip install './copyleft[ase,propka]'
```

```python
from ase.build import bulk
from chem_rs_lgpl.ase import EMT

atoms = bulk("Cu", "fcc", a=3.6).repeat((2, 2, 2))
atoms.calc = EMT()
print(atoms.get_potential_energy(), atoms.get_forces().shape)
```

For existing code, call `chem_rs_lgpl.ase.install()` before importing `ase.calculators.emt.EMT` and use `uninstall()` to restore the module attribute. For PROPKA, install before creating the model with `propka.run.single()`. The aliases are process-wide and previously captured objects keep their original bindings.

已有 ASE 代码可先调用 `chem_rs_lgpl.ase.install()`，再导入 EMT。运行 PROPKA 时先安装补丁，再调用 `propka.run.single()` 创建模型。补丁作用于当前进程，`uninstall()` 恢复上游模块属性。

```python
from chem_rs_lgpl import propka
from propka.run import single

propka.install()
try:
    molecule = single("structure.pdb", write_pka=False)
finally:
    propka.uninstall()
```

## Measurements and verification · 实测与验证

Historical benchmarks from a four-core x86-64 VM running Python 3.13. Reproduce with [EMT](bench/bench_emt.py) or [PROPKA](bench/bench_propka.py).

| Case | Size | Upstream | chem-rs-lgpl | Speed-up |
|---|---|---:|---:|---:|
| ASE EMT forces + stress per MD step | 108 Cu atoms | 9.13 ms | 1.26 ms | 7× |
| ASE EMT forces + stress per MD step | 2,048 Cu atoms | 154 ms | 14.9 ms | 10× |
| ASE EMT forces + stress per MD step | 16,384 Cu atoms | 1.33 s | 106 ms | 13× |
| PROPKA `run.single` (1ia1) | 3,243 atoms | 0.88 s | 0.21 s | 4.1× |
| PROPKA `run.single` (1of6) | 20,912 atoms | 30.8 s | 7.08 s | 4.4× |

From the repository root, run the parity tests with the published PoseBusters example structures. EMT tests compare energies, forces and stress across bulk, slab, cluster and mixed-species structures. PROPKA tests compare each reported group's pKa, buried fraction, desolvation energy and determinants exactly on the selected fixtures.

```sh
python -m pip install pytest 'posebusters==0.6.5'
python -m pytest copyleft/tests
cargo test --locked --workspace --manifest-path copyleft/Cargo.toml
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**.
