# qc-rs

**Rust acceleration for quantum-chemistry tooling: MORFEUS, xyz2graph.**<br>
**为量子化学工具提供加速：MORFEUS、xyz2graph。**

A themed front door to [chem-rs](../../README.md): it installs `chem-rs` and exposes its qc modules under
one name. The modules are the same objects as in `chem_rs`, so results, tests and benchmarks are those in the main README.<br>
这是 chem-rs 的主题入口：安装 `chem-rs`，并以一个名字提供其中相关的模块；模块与 `chem_rs` 中完全相同，结果、测试与基准见主 README。

| Module | Same as |
|---|---|
| `qc_rs.morfeus` | `chem_rs.morfeus` |
| `qc_rs.xyz2graph` | `chem_rs.xyz2graph` |

```python
import qc_rs
qc_rs.install_all()        # patch every installed upstream library listed above / 为已安装的上游库全部启用加速
from qc_rs import morfeus  # or use one module directly / 或单独使用某个模块
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
