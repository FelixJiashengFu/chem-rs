# chem-rs

[English](README.md) · **简体中文** · [中文操作指南](docs/USER-GUIDE.zh-CN.md) · [基准复现](docs/BENCHMARKS.md) · [库清单](docs/LIBRARIES.md)

[![CI](https://github.com/FelixJiashengFu/chem-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/FelixJiashengFu/chem-rs/actions/workflows/ci.yml)

chem-rs 为 Python 化学库中的特定函数提供 Rust 加速。你可以在自己的代码里直接调用加速 API，把一组输入交给批处理函数，或显式启用补丁，让现有程序继续通过上游库运行。Rust 内核通过 PyO3 暴露给 Python。一些模块使用缓存、减少 Python 对象构造，或复用上游已有的编译代码。

## 从一个可以核对的例子开始

| 输入 | 操作 | 预期结果 |
| --- | --- | --- |
| `H2O`、`CO2`、`C6H12O6` | 平均式量 | 约 18.015、44.010、180.156 Da |
| `O`、`CCO`、`C(` | SMILES 批量编码为 SELFIES | `["[O]", "[C][C][O]", None]`，最后一项是无效输入 |

### 从源码安装

仓库清单版本为 **0.1.0**。截至 **2026-12-10**，公开仓库未建立版本标签或 GitHub Release，下列六个分发包也未在公开 PyPI 上发布。可复现的环境应同时记下 Git 提交和 Python 依赖版本。

构建扩展需要 **Rust 1.85 或更新版本**、Cargo、C 编译和链接工具，并使用 **CPython 3.10 或更新版本**。以下示例使用 3.13。示例中的 molmass 版本要求 Python 3.12 或更新版本。完整上游对照测试使用 3.13。

```bash
git clone https://github.com/FelixJiashengFu/chem-rs.git
cd chem-rs
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install . molmass==2026.11.1 selfies==2.2.0
```

Windows PowerShell 下可用 `py -3.13 -m venv .venv` 和 `.venv\Scripts\Activate.ps1`。构建需要对应 Rust 目标平台的链接器。

```python
import numpy as np
from chem_rs import molmass, selfies

masses = molmass.batch_mass(["H2O", "CO2", "C6H12O6"])
np.testing.assert_allclose(masses, [18.015, 44.010, 180.156], atol=0.01)
print(np.round(masses, 3))

encoded = selfies.encoder_batch(["O", "CCO", "C("], errors="none")
assert encoded == ["[O]", "[C][C][O]", None]
print(encoded)
```

想在本地修改和调试时，可在已激活的虚拟环境执行 `python -m pip install 'maturin>=1.9,<2'`，再执行 `maturin develop --release --locked`。修改 Rust 后重新构建。按所用模块安装对应的上游依赖。`chem_rs.numpress` 可独立处理 Numpress 数据，无需安装上游 Numpress 包。

## 怎么接入现有项目

| 方式 | 使用场景 | 示例 |
| --- | --- | --- |
| 直接导入 | 可以修改执行计算的代码 | `from chem_rs.molmass import Formula` |
| 批量调用 | 一次处理大量输入，减少 Python 调用成本 | `molmass.batch_mass(formulas)` |
| 显式补丁 | 现有代码通过上游库调用特定函数 | `chem_rs.pymbar.install()` |
| 主题包 | 按材料、谱学或几何工具集中使用模块 | `from cryst_rs import pymatgen` |
| 独立包 | 使用 ASE EMT、PROPKA 或 RamPy 的移植 | [独立 copyleft 包](#独立-copyleft-包) |

补丁对当前 Python 进程生效。可用 `try/finally` 配对调用模块的 `install()` 和 `uninstall()`。如果下游已经用 `from … import …` 绑定了原来的函数，尽量在新进程中先安装补丁，再导入下游。有关批量输入、单位、贴合上游测试的方法及故障排查，请见 [中文操作指南](docs/USER-GUIDE.zh-CN.md)。

## 功能覆盖

历史清单列出 **198** 个项目，其中 **57** 个列为 Tier A，进入重点性能排查或可行性分析。记录结果为 **17 项主包内 Rust 集成、3 项独立 copyleft 集成、5 项 Python 优化、1 项间接集成、31 项其他排查结果**。清单同时记录了无法构建、已有编译实现和开销主要位于 I/O 等情况。 [完整清单](docs/LIBRARIES.md)

| 领域 | 模块 | 主要支持范围 |
| --- | --- | --- |
| 化学式 | `chemformula`、`chemlib`、`molmass`、`periodictable`、`pyvalem` | 公式解析、元素计数、质量、同位素谱或公式属性，具体随模块而异 |
| 分子表示 | `pysmiles`、`selfies` | SMILES 的部分芳香性与图算法，SELFIES 编解码及批量表示转换 |
| 光谱和核磁 | `chemotools`、`matchms`、`nmrsim` | 基线和平滑、余弦谱图比较、二阶自旋系统 |
| 质谱与蛋白质组 | `pymzml`、`numpress`、`pyteomics` | MS-Numpress 编解码和部分肽段质量、碎片、等电点、保留时间评分 |
| 电化学 | `impedance` | 受支持电路的计算与参数扫描 |
| 几何和材料 | `morfeus`、`xyz2graph`、`jarvis` | 可及面、埋藏体积、锥角和立体角、XYZ 成键、CFID 邻域及角分布 |
| 自由能 | `pymbar` | 部分时间序列统计、平衡检测和去相关采样。alchemlyb 可经补丁间接受益 |
| Python 优化 | `pint`、`mendeleev`、`matminer`、`pymatgen`、`prolif` | 单位转换、元素缓存、RDF/PRDF、衍射反射族、范德华接触的选定路径 |

不同 API 的兼容性分别验证。对照测试核查部分输出值、类型、顺序和异常，并针对浮点运算使用各自的容差。某些包装器对不受支持的输入会调用上游。每个上游库的独立覆盖范围见 [英文功能表](README.md#which-paths-are-covered)，测试版本见 [对照测试依赖](tests/requirements-parity.txt)。

源码另含实验性 `chem_rs.msp` 模块。常规测试覆盖离线逻辑。模型、外部权重和发布数据另有依赖，端到端生成结果需要单独验证。 [离线测试](tests/test_msp.py) · [第三方条款](THIRD_PARTY_NOTICES.md)

## 独立分析工具

两个模块只使用 NumPy，可直接处理测量或模拟结果，无需为它们安装额外的上游包。

| 模块 | 功能 | 操作指南 |
| --- | --- | --- |
| `chem_rs.diffraction` | 用布拉格定律双向换算衍射角 2θ 与晶面间距。 | [衍射峰位与间距](docs/USER-GUIDE.zh-CN.md#换算衍射峰角度和晶面间距) |
| `chem_rs.spectra` | 对单条或批量光谱按最大绝对峰高或带符号面积归一化，支持区间积分及直线背景扣除。 | [光谱归一化与积分](docs/USER-GUIDE.zh-CN.md#归一化与积分光谱) |

## 主题包与独立发行

### 主题包

| 包 | 模块 |
| --- | --- |
| [cryst-rs](packages/cryst-rs) | JARVIS、matminer、pymatgen |
| [spectra-rs](packages/spectra-rs) | chemotools、impedance、matchms、nmrsim、Numpress、pymzML、Pyteomics |
| [qc-rs](packages/qc-rs) | MORFEUS、xyz2graph |

主题包复用 `chem_rs` 的模块对象。从仓库根目录执行 `python -m pip install . ./packages/cryst-rs pymatgen`，即可使用 `cryst_rs.pymatgen`。各主题包的 `install_all()` 补丁只涉及提供安装钩子的模块。未安装的上游可跳过，上游本身的导入故障会报出。同一个进程中，每个补丁请选择模块级或主题包级的控制方式，两者会修改相同的上游属性。`matchms` 与 `numpress` 通过直接调用使用。

### 独立 copyleft 包

| 包 | 许可证 | 支持范围 |
| --- | --- | --- |
| [chem-rs-lgpl](copyleft/README.md) | LGPL-2.1-only | ASE EMT 能量、力和应力，PROPKA 脱溶剂化和主链候选搜索 |
| [chem-rs-gpl](copyleft/gpl/README.md) | GPL-2.0-only | RamPy 的 ALS、arPLS、drPLS 和 Whittaker 计算路径 |

两个包各有构建、上游依赖、对照测试与许可文件。在项目根目录可分别执行 `python -m pip install './copyleft[ase,propka]'` 或 `python -m pip install './copyleft/gpl[rampy]'`。

## 结构、性能与复现

`python/chem_rs/` 接收 Python 输入、提供包装和补丁。`python/src/` 提供 PyO3 绑定及 NumPy 数据和错误转换。`crates/` 保存 Rust 内核和共享算法。`packages/` 提供主题命名空间，`copyleft/` 包含独立 Rust 工作区和 Python 构建。 [架构图](README.md#how-the-code-is-organized)

| 2026-12-10 实测负载 | 上游 | chem-rs 直接调用 | chem-rs 批处理 |
| --- | ---: | ---: | ---: |
| 1,000 条 SMILES 转 SELFIES | 200 ms | 6.63 ms | 2.86 ms |
| 998 个化学式求质量 | 25.1 ms | 4.29 ms | 1.99 ms |
| 2,000 组阻抗参数 × 70 个频点 | 1.61 s | 187 ms | 6.48 ms |
| 5,000 个原子的 XYZ 读取和成键，独立环境 | 947 ms | 43.4 ms | — |

主基准使用 Linux x86-64、CPython 3.13.18 和 release 模式构建，共 39 个用例，每项测三轮。机器同时运行其他验证任务。批处理可能同时减少 Python 调用并利用多个 CPU 核心。 [基准复现指南](docs/BENCHMARKS.md) · [12 月完整记录](bench/RESULTS-2026-12-10.md) · [11 月历史记录](bench/RESULTS.md)

```bash
cargo test --workspace --locked
python -m pip install . pytest -r tests/requirements-parity.txt
python -m pip check
python -m pytest tests --ignore=tests/test_xyz2graph.py -ra

python3.13 -m venv .venv-xyz
.venv-xyz/bin/python -m pip install . pytest -r tests/requirements-xyz2graph.txt
.venv-xyz/bin/python -m pytest tests/test_xyz2graph.py -ra
```

`xyz2graph` 和 `matchms` 的 NetworkX 版本要求不相容，所以要在独立环境运行。报告差异时，尽量附上提交号、Python 和上游版本、最小输入及两边的结果。 [CI 配置](.github/workflows/ci.yml) · [提交问题](https://github.com/FelixJiashengFu/chem-rs/issues)

## 许可证与维护

项目代码按相关 crate 或文件采用 [MIT](LICENSE-MIT) 或 [Apache 2.0](LICENSE-APACHE)。移植部分保留各自的上游条款。 [第三方声明](THIRD_PARTY_NOTICES.md)

由 [Fe (@FelixJiashengFu)](https://github.com/FelixJiashengFu) 和 [贡献者](CONTRIBUTORS.md) 维护。姊妹项目 [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) 专注热力学与动力学。
