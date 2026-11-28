# qc-rs

**Rust acceleration for quantum-chemistry tooling: MORFEUS, xyz2graph.**<br>
**为量子化学工具提供加速：MORFEUS、xyz2graph。**

A themed front door to [chem-rs](../../README.md): it installs `chem-rs` and exposes its qc modules under
one name. The modules are the same objects as in `chem_rs`, so results, tests and benchmarks are those in the main README.<br>
这是 chem-rs 的主题入口：安装 `chem-rs`，并以一个名字提供其中相关的模块；模块与 `chem_rs` 中完全相同，结果、测试与基准见主 README。

| Module 模块 | Same as 等同于 | What it does | 功能 |
|---|---|---|---|
| `qc_rs.morfeus` | `chem_rs.morfeus` | MORFEUS SASA and buried volume (4–5×), cone angle (52–80×) and solid angle (5×), all identical to MORFEUS | MORFEUS 的 SASA 与埋藏体积（4–5×）、锥角（52–80×）与立体角（5×），结果与 MORFEUS 完全一致 |
| `qc_rs.xyz2graph` | `chem_rs.xyz2graph` | xyz2graph bond detection with a cell list, 6–50×; 100,000 atoms in 0.5 s | xyz2graph 成键判断改用格子链表，6–50×；10 万原子 0.5 秒 |

```python
import qc_rs
qc_rs.install_all()        # patch every installed upstream library listed above / 为已安装的上游库全部启用加速
from qc_rs import morfeus  # or use one module directly / 或单独使用某个模块
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
