# chem-rs-gpl

**Rust ports of GPL-licensed chemistry code: RamPy's Whittaker-type baselines.**<br>
**GPL 许可化学代码的 Rust 移植：RamPy 的 Whittaker 类基线。**

Part of [chem-rs](../../README.md). This package is licensed **GPL-2.0-only**, like the RamPy code it ports
(RamPy ships the GPL-2 text). It is separate from `chem-rs` (MIT/Apache-2.0) and `chem-rs-lgpl` (LGPL), and neither
depends on it.<br>
属于 chem-rs 项目。RamPy 附带的是 GPL-2 许可，所以本包以 **GPL-2.0-only** 发布，与 `chem-rs`（MIT/Apache-2.0）和 `chem-rs-lgpl`（LGPL）分开，二者都不依赖本包。

| Function 函数 | What changes | 改动 | Results 结果 |
|---|---|---|---|
| `als_baseline`, `arPLS_baseline`, `drPLS_baseline`, `whittaker` | Rust assembles and solves five diagonals in O(L) time and storage per solve. RamPy 0.6.4 uses a dense second-difference construction in ALS, arPLS and Whittaker. Its drPLS path already assembles the penalty with sparse diagonals. | Rust 每次求解以 O(L) 的时间和空间构造并求解五条对角线。RamPy 0.6.4 的 ALS、arPLS 与 Whittaker 由稠密矩阵构造二阶差分，drPLS 则已使用稀疏对角线。 | Compared on test signals using 1e-9 of the signal scale, or 1e-6 for selected ill-conditioned systems / 在测试信号上以对应数值容差比较 |

## Install and use · 安装与使用

From the repository root in an activated virtual environment with Python 3.10 or newer and Rust 1.85 or newer.

在仓库根目录的虚拟环境中运行，需 Python 3.10+ 和 Rust 1.85+。

```sh
python -m pip install './copyleft/gpl[rampy]'
```

```python
import numpy as np
from chem_rs_gpl import rampy as rr

x = np.linspace(0, 1, 400)
signal = 0.5 * x + np.exp(-((x - 0.6) / 0.08) ** 2)
baseline = rr.als_baseline(signal, lam=1e5, p=0.01, niter=10)
corrected = signal - baseline
```

To accelerate existing RamPy code, call `rr.install()` before capturing the baseline functions. The patch applies to `rampy.baseline(..., method=...)` for `"als"`, `"arPLS"`, `"drPLS"` and `"whittaker"`, and to `rampy.smooth(..., method="whittaker")`. Call `rr.uninstall()` to restore module attributes. arPLS returns a flat signal directly, stops when residual weights cannot be estimated, and warns after 1000 iterations if it has yet to converge.

已有 RamPy 代码可先调用 `rr.install()`。上述四种基线方法和 Whittaker 平滑会使用 Rust 求解器，`rr.uninstall()` 恢复上游模块属性。arPLS 对平坦信号直接返回，无法估计残差权重时提前结束，达到 1000 次仍未收敛时会告警。

## Measurements and verification · 实测与验证

The original benchmark used the signals and settings in [bench_rampy.py](bench/bench_rampy.py). Actual speedups depend on spectrum length, convergence and the SciPy/NumPy versions.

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

From the repository root with RamPy installed.

```sh
python -m pip install pytest
python -m pytest copyleft/gpl/tests
cargo test --locked --workspace --manifest-path copyleft/gpl/Cargo.toml
```

Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**.
