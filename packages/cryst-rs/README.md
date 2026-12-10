# cryst-rs

**Selected accelerators for JARVIS-Tools, matminer, and pymatgen.**<br>
**为材料科学提供加速：JARVIS-Tools、matminer、pymatgen。**

This package depends on [chem-rs](https://github.com/FelixJiashengFu/chem-rs)
and exposes the same wrapper modules. The speedups below are historical
measurements for specific workloads. [Benchmark results](https://github.com/FelixJiashengFu/chem-rs/blob/main/bench/RESULTS.md)

本软件包依赖 chem-rs，提供同一组封装模块。下表倍数来自特定用例的历史测量。

| Module 模块 | Same as 等同于 | What it does | 功能 |
|---|---|---|---|
| `cryst_rs.jarvis` | `chem_rs.jarvis` | JARVIS-Tools CFID `NeighborsAnalysis` (neighbour, angle, dihedral distributions) in Rust, 97–190× | JARVIS-Tools 的 CFID `NeighborsAnalysis`（邻居、键角、二面角分布），Rust 实现，97–190× |
| `cryst_rs.matminer` | `chem_rs.matminer` | matminer RDF and partial RDF featurizers from pymatgen's compiled neighbour list, 77–82× | matminer 的 RDF 与偏 RDF 特征，基于 pymatgen 编译的邻居列表，77–82× |
| `cryst_rs.pymatgen` | `chem_rs.pymatgen` | pymatgen XRD / neutron diffraction crystal families without the pairwise permutation test, 3× | pymatgen XRD/中子衍射晶面族，免去两两置换比较，3× |

Install from the chem-rs repository root. Choose the upstream libraries you need.

从 chem-rs 仓库根目录安装，按需选择上游库。

```sh
python -m pip install . ./packages/cryst-rs
python -m pip install jarvis-tools matminer pymatgen
```

```python
from cryst_rs import jarvis  # direct use / 直接使用

import cryst_rs

patched = cryst_rs.install_all()
try:
    print(patched)  # names patched in this process / 当前进程中启用补丁的模块
finally:
    cryst_rs.uninstall_all()
```

Group installation skips missing upstreams and reports errors from installed but broken dependencies.
Install the patches before importing the upstream symbols you want to accelerate. Previously imported
references can still point to their originals. Use one patch control per shim throughout a process.
The per-module and group calls modify the same upstream attributes. All three shims offer opt-in patches. / 三个模块均提供可选的上游补丁。

批量安装会跳过尚未安装的上游库。已安装库如果存在导入错误，调用会报错。
请先启用补丁，再导入要加速的上游符号。此前导入的引用可能仍然指向原实现。
同一进程中，同一个模块请选择一种补丁管理方式。模块级和批量控制修改的是同一组上游引用。

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
