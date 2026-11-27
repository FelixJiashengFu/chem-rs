# spectra-rs

**Rust acceleration for spectroscopy and mass spectrometry: matchms, nmrsim, Pyteomics, chemotools, impedance.py, MS-Numpress/pymzML.**<br>
**为谱学与质谱提供加速：matchms、nmrsim、Pyteomics、chemotools、impedance.py、MS-Numpress/pymzML。**

A themed front door to [chem-rs](../../README.md): it installs `chem-rs` and exposes its spectra modules under
one name. The modules are the same objects as in `chem_rs`, so results, tests and benchmarks are those in the main README.<br>
这是 chem-rs 的主题入口：安装 `chem-rs`，并以一个名字提供其中相关的模块；模块与 `chem_rs` 中完全相同，结果、测试与基准见主 README。

| Module | Same as |
|---|---|
| `spectra_rs.matchms` | `chem_rs.matchms` |
| `spectra_rs.nmrsim` | `chem_rs.nmrsim` |
| `spectra_rs.pyteomics` | `chem_rs.pyteomics` |
| `spectra_rs.chemotools` | `chem_rs.chemotools` |
| `spectra_rs.impedance` | `chem_rs.impedance` |
| `spectra_rs.numpress` | `chem_rs.numpress` |
| `spectra_rs.pymzml` | `chem_rs.pymzml` |

```python
import spectra_rs
spectra_rs.install_all()        # patch every installed upstream library listed above / 为已安装的上游库全部启用加速
from spectra_rs import matchms  # or use one module directly / 或单独使用某个模块
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
