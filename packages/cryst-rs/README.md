# cryst-rs

**Rust acceleration for materials science: JARVIS-Tools, matminer, pymatgen.**<br>
**为材料科学提供加速：JARVIS-Tools、matminer、pymatgen。**

A themed front door to [chem-rs](../../README.md): it installs `chem-rs` and exposes its cryst modules under
one name. The modules are the same objects as in `chem_rs`, so results, tests and benchmarks are those in the main README.<br>
这是 chem-rs 的主题入口：安装 `chem-rs`，并以一个名字提供其中相关的模块；模块与 `chem_rs` 中完全相同，结果、测试与基准见主 README。

| Module | Same as |
|---|---|
| `cryst_rs.jarvis` | `chem_rs.jarvis` |
| `cryst_rs.matminer` | `chem_rs.matminer` |
| `cryst_rs.pymatgen` | `chem_rs.pymatgen` |

```python
import cryst_rs
cryst_rs.install_all()        # patch every installed upstream library listed above / 为已安装的上游库全部启用加速
from cryst_rs import jarvis  # or use one module directly / 或单独使用某个模块
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
