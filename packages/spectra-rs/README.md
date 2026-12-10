# spectra-rs

**Rust acceleration for spectroscopy and mass spectrometry: matchms, nmrsim, Pyteomics, chemotools, impedance.py, MS-Numpress/pymzML.**<br>
**为谱学与质谱提供加速：matchms、nmrsim、Pyteomics、chemotools、impedance.py、MS-Numpress/pymzML。**

This package depends on [chem-rs](https://github.com/FelixJiashengFu/chem-rs)
and exposes the same wrapper modules. The speedups below are historical
measurements for specific workloads. [Benchmark results](https://github.com/FelixJiashengFu/chem-rs/blob/main/bench/RESULTS.md)

本软件包依赖 chem-rs，提供同一组封装模块。下表倍数来自特定用例的历史测量。

| Module 模块 | Same as 等同于 | What it does | 功能 |
|---|---|---|---|
| `spectra_rs.matchms` | `chem_rs.matchms` | matchms CosineGreedy / ModifiedCosineGreedy spectral similarity and all-vs-all matrices, 129–201× | matchms 的 CosineGreedy / ModifiedCosineGreedy 谱图相似度与全对全矩阵，129–201× |
| `spectra_rs.nmrsim` | `chem_rs.nmrsim` | nmrsim second-order spin-system NMR simulation, 15–296× | nmrsim 二阶自旋体系 NMR 模拟，15–296× |
| `spectra_rs.pyteomics` | `chem_rs.pyteomics` | Pyteomics peptide masses, pI, charge, retention time and fragments, bit-identical; batch 31–135× | Pyteomics 肽段质量、pI、电荷、保留时间与碎片，逐位一致；批量 31–135× |
| `spectra_rs.chemotools` | `chem_rs.chemotools` | chemotools AsLS / AirPLS / ArPLS baseline correction, 7–8× | chemotools 的 AsLS / AirPLS / ArPLS 基线校正，7–8× |
| `spectra_rs.impedance` | `chem_rs.impedance` | impedance.py equivalent-circuit evaluation and fitting (same fits, 6×) and `simulate()` for parameter sweeps (147×) | impedance.py 等效电路求值与拟合（拟合结果相同，6×），`simulate()` 用于参数扫描（147×） |
| `spectra_rs.numpress` | `chem_rs.numpress` | MS-Numpress linear / pic / slof codec with the `pynumpress` API, 169× | MS-Numpress linear/pic/slof 编解码，接口同 `pynumpress`，169× |
| `spectra_rs.pymzml` | `chem_rs.pymzml` | plugs the numpress codec into pymzML, so compressed mzML files read without Cython | 把 numpress 编解码接入 pymzML，无需 Cython 即可读取压缩的 mzML |

Install from the chem-rs repository root. Choose the upstream libraries you need.

从 chem-rs 仓库根目录安装，按需选择上游库。

```sh
python -m pip install . ./packages/spectra-rs
python -m pip install matchms nmrsim pyteomics chemotools impedance pymzml
```

```python
from spectra_rs import matchms  # direct use / 直接使用

import spectra_rs

patched = spectra_rs.install_all()
try:
    print(patched)  # names patched in this process / 当前进程中启用补丁的模块
finally:
    spectra_rs.uninstall_all()
```

Group installation skips missing upstreams and reports errors from installed but broken dependencies.
Install the patches before importing the upstream symbols you want to accelerate. Previously imported
references can still point to their originals. Use one patch control per shim throughout a process.
The per-module and group calls modify the same upstream attributes. Use Matchms and Numpress through direct imports. / Matchms 和 Numpress 通过直接导入使用。

批量安装会跳过尚未安装的上游库。已安装库如果存在导入错误，调用会报错。
请先启用补丁，再导入要加速的上游符号。此前导入的引用可能仍然指向原实现。
同一进程中，同一个模块请选择一种补丁管理方式。模块级和批量控制修改的是同一组上游引用。

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
