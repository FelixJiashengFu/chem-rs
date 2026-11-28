# spectra-rs

**Rust acceleration for spectroscopy and mass spectrometry: matchms, nmrsim, Pyteomics, chemotools, impedance.py, MS-Numpress/pymzML.**<br>
**为谱学与质谱提供加速：matchms、nmrsim、Pyteomics、chemotools、impedance.py、MS-Numpress/pymzML。**

A themed front door to [chem-rs](../../README.md): it installs `chem-rs` and exposes its spectra modules under
one name. The modules are the same objects as in `chem_rs`, so results, tests and benchmarks are those in the main README.<br>
这是 chem-rs 的主题入口：安装 `chem-rs`，并以一个名字提供其中相关的模块；模块与 `chem_rs` 中完全相同，结果、测试与基准见主 README。

| Module 模块 | Same as 等同于 | What it does | 功能 |
|---|---|---|---|
| `spectra_rs.matchms` | `chem_rs.matchms` | matchms CosineGreedy / ModifiedCosineGreedy spectral similarity and all-vs-all matrices, 129–201× | matchms 的 CosineGreedy / ModifiedCosineGreedy 谱图相似度与全对全矩阵，129–201× |
| `spectra_rs.nmrsim` | `chem_rs.nmrsim` | nmrsim second-order spin-system NMR simulation, 15–296× | nmrsim 二阶自旋体系 NMR 模拟，15–296× |
| `spectra_rs.pyteomics` | `chem_rs.pyteomics` | Pyteomics peptide masses, pI, charge, retention time and fragments, bit-identical; batch 31–135× | Pyteomics 肽段质量、pI、电荷、保留时间与碎片，逐位一致；批量 31–135× |
| `spectra_rs.chemotools` | `chem_rs.chemotools` | chemotools AsLS / AirPLS / ArPLS baseline correction, 7–8× | chemotools 的 AsLS / AirPLS / ArPLS 基线校正，7–8× |
| `spectra_rs.impedance` | `chem_rs.impedance` | impedance.py equivalent-circuit evaluation and fitting (same fits, 6×) and `simulate()` for parameter sweeps (147×) | impedance.py 等效电路求值与拟合（拟合结果相同，6×），`simulate()` 用于参数扫描（147×） |
| `spectra_rs.numpress` | `chem_rs.numpress` | MS-Numpress linear / pic / slof codec with the `pynumpress` API, 169× | MS-Numpress linear/pic/slof 编解码，接口同 `pynumpress`，169× |
| `spectra_rs.pymzml` | `chem_rs.pymzml` | plugs the numpress codec into pymzML, so compressed mzML files read without Cython | 把 numpress 编解码接入 pymzML，无需 Cython 即可读取压缩的 mzML |

```python
import spectra_rs
spectra_rs.install_all()        # patch every installed upstream library listed above / 为已安装的上游库全部启用加速
from spectra_rs import matchms  # or use one module directly / 或单独使用某个模块
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
