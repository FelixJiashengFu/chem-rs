# qc-rs

**Rust acceleration for quantum-chemistry tooling: MORFEUS, xyz2graph.**<br>
**为量子化学工具提供加速：MORFEUS、xyz2graph。**

This package depends on [chem-rs](https://github.com/FelixJiashengFu/chem-rs)
and exposes the same wrapper modules. The speedups below are historical
measurements for specific workloads. [Benchmark results](https://github.com/FelixJiashengFu/chem-rs/blob/main/bench/RESULTS.md)

本软件包依赖 chem-rs，提供同一组封装模块。下表倍数来自特定用例的历史测量。

| Module 模块 | Same as 等同于 | What it does | 功能 |
|---|---|---|---|
| `qc_rs.morfeus` | `chem_rs.morfeus` | MORFEUS SASA and buried volume (4–5×), cone angle (52–80×) and solid angle (5×) on the measured workloads | MORFEUS 的 SASA 与埋藏体积（4–5×）、锥角（52–80×）与立体角（5×），倍数对应已测用例 |
| `qc_rs.xyz2graph` | `chem_rs.xyz2graph` | xyz2graph bond detection with a cell list, 6–50×; 100,000 atoms in 0.5 s | xyz2graph 成键判断改用格子链表，6–50×；10 万原子 0.5 秒 |

Install from the chem-rs repository root. Choose the upstream libraries you need.

从 chem-rs 仓库根目录安装，按需选择上游库。

```sh
python -m pip install . ./packages/qc-rs
python -m pip install morfeus-ml xyz2graph
```

```python
from qc_rs import morfeus  # direct use / 直接使用

import qc_rs

patched = qc_rs.install_all()
try:
    print(patched)  # names patched in this process / 当前进程中启用补丁的模块
finally:
    qc_rs.uninstall_all()
```

Group installation skips missing upstreams and reports errors from installed but broken dependencies.
Install the patches before importing the upstream symbols you want to accelerate. Previously imported
references can still point to their originals. Use one patch control per shim throughout a process.
The per-module and group calls modify the same upstream attributes. Both shims offer opt-in patches. / 两个模块均提供可选的上游补丁。

批量安装会跳过尚未安装的上游库。已安装库如果存在导入错误，调用会报错。
请先启用补丁，再导入要加速的上游符号。此前导入的引用可能仍然指向原实现。
同一进程中，同一个模块请选择一种补丁管理方式。模块级和批量控制修改的是同一组上游引用。

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**. Licence: MIT OR Apache-2.0 (ported code keeps its
upstream licence, see the chem-rs THIRD_PARTY_NOTICES).
