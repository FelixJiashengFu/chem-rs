# chem-rs-gpl

**Rust ports of GPL-licensed chemistry code: RamPy's Whittaker-type baselines.**<br>
**GPL 许可化学代码的 Rust 移植：RamPy 的 Whittaker 类基线。**

Part of [chem-rs](../../README.md). This package is licensed **GPL-2.0-only**, like the RamPy code it ports
(RamPy ships the GPL-2 text). It is separate from `chem-rs` (MIT/Apache-2.0) and `chem-rs-lgpl` (LGPL), and neither
depends on it.<br>
属于 chem-rs 项目。RamPy 附带的是 GPL-2 许可，所以本包以 **GPL-2.0-only** 发布，与 `chem-rs`（MIT/Apache-2.0）和 `chem-rs-lgpl`（LGPL）分开，二者都不依赖本包。

| Function 函数 | What changes | 改动 | Results 结果 |
|---|---|---|---|
| `als_baseline`, `arPLS_baseline`, `drPLS_baseline`, `whittaker` | RamPy builds the second-difference penalty from a dense `np.diff(np.eye(L), 2)` (O(L²) time and memory) and solves with SuperLU; here the pentadiagonal system is assembled as five bands and solved in O(L) in Rust. RamPy's weight updates and stopping rules are unchanged. | RamPy 用稠密的 `np.diff(np.eye(L), 2)` 构造二阶差分惩罚（时间与内存都是 O(L²)），再用 SuperLU 求解；这里把五对角方程组按五条带存储，在 Rust 中以 O(L) 求解。RamPy 的权重更新与停止条件不变。 | to round-off: 1e-9 of the signal scale for ordinary λ, 1e-6 when the system is ill-conditioned (λ = 1e7, or a third of the weights zero), where SuperLU's own error is of the same size / 舍入误差内 |

```python
from chem_rs_gpl import rampy as rr
rr.install()   # rampy.baseline(x, y, method="als" | "arPLS" | "drPLS" | "whittaker") now uses Rust
```

| Case (`bench/bench_rampy.py`) | Points | RamPy | chem-rs-gpl | Speed-up |
|---|---:|---:|---:|---:|
| `als_baseline` (λ = 1e5, 10 iterations) | 2,000 | 77.4 ms | 628 µs | 123× |
| `arPLS_baseline` | 2,000 | 82.1 ms | 1.86 ms | 44× |
| `drPLS_baseline` (100 iterations) | 2,000 | 32.2 ms | 3.23 ms | 10× |
| `whittaker` | 2,000 | 66.7 ms | 57.7 µs | 1,157× |
| `als_baseline` | 5,000 | 410 ms | 1.54 ms | 266× |
| `whittaker` | 5,000 | 375 ms | 146 µs | 2,569× |

Most of the gain comes from not building the dense L × L matrix, which is an upstream inefficiency rather than
Rust arithmetic; the banded solve then beats SuperLU by a further factor.<br>
大部分加速来自不再构造稠密的 L × L 矩阵，这是上游实现的低效，不是 Rust 运算本身；带状求解又比 SuperLU 再快一截。

Build: `pip install maturin && maturin develop --release` in this directory.
Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**.
