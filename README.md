# chem-rs

**Rust acceleration for the Python chemistry stack: formulas, SMILES/SELFIES, and (in later batches) spectra, quantum-chemistry tooling, materials and biomolecules.**<br>
**为 Python 化学生态提供 Rust 加速：化学式、SMILES/SELFIES，后续批次覆盖谱学、量化工具、材料与生物大分子。**

[English](#english) · [中文](#中文)

Companion to [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) (thermodynamics and kinetics).
Maintained by **Fe ([@FelixJiashengFu](https://github.com/FelixJiashengFu))**.

---

## English

chem-rs ports the hot paths of open-source Python chemistry libraries to Rust and exposes them back to Python through PyO3.
Each `chem_rs.<library>` module is a **drop-in**: same names, same arguments, and the same results as the upstream
library, down to value types, dictionary key order and exception messages. Where a library's behaviour depends on
CPython or networkx internals (set iteration order, dict order, matching tie-breaks), those internals are replicated,
not approximated. Anything the Rust path does not cover is passed to the upstream library, so callers never see a
difference except the speed.

### Batch 1 coverage: elements, formulas, units, line notations

| Upstream (version tested) | Python module | What runs in Rust | Upstream licence |
|---|---|---|---|
| [SELFIES](https://github.com/aspuru-guzik-group/selfies) 2.2.0 | `chem_rs.selfies` | encoder and decoder, including kekulization (CPython `set.pop` order is emulated so the same Kekulé structure is chosen), constraints, `split_selfies`, `len_selfies`, label encoding | Apache-2.0 |
| [molmass](https://github.com/cgohlke/molmass) 2026.11.1 | `chem_rs.molmass` | formula parser, masses, composition, Hill formula, isotope spectrum (dense convolution) | BSD-3-Clause |
| [periodictable](https://github.com/python-periodictable/periodictable) 2.1.0 | `chem_rs.periodictable` | the pyparsing compound grammar, replayed as a PEG with identical whitespace, ordered-choice and no-backtrack semantics | public domain |
| [chemformula](https://github.com/molshape/ChemFormula) 1.5.1 | `chem_rs.chemformula` | clean-up, bracket resolution, element counting | MIT |
| [PyValem](https://github.com/xnx/pyvalem) 3.1.0 | `chem_rs.pyvalem` | the pyparsing formula grammar (prefixes, isotopes, radicals, charges, bracketed moieties) and the whole attribute builder (`formula`, `html`, `latex`, `slug`, `charge`, `natoms`, `rmm`, `atoms`, `atom_stoich`) | Apache-2.0 |
| [chemlib](https://github.com/harirakul/chemlib) 2.2.4 | `chem_rs.chemlib` | the two-regex formula parser (quirks included); element properties are read from chemlib's table once instead of a pandas boolean-mask lookup per *atom* | MIT |
| [PySMILES](https://github.com/pckroon/pysmiles) 2.1.1 | `chem_rs.pysmiles` | `correct_aromatic_rings`: networkx's blossom `max_weight_matching`, `biconnected_components`, `cycle_basis` and bounded `simple_cycles`, together with CPython set slot order, tuple hashing and networkx subgraph-view iteration rules, so the same matching and the same cycles come out | Apache-2.0 (networkx: BSD-3-Clause) |
| [mendeleev](https://github.com/lmmentel/mendeleev) 1.4.0 | `chem_rs.mendeleev` | nothing: the 200 ms per `element()` call is SQLAlchemy loading ~19,000 ORM rows. A per-process cache removes it (see below) | MIT |
| [Pint](https://github.com/hgrecco/pint) 0.24.4 | `chem_rs.pint` | nothing: scalar conversions are Python bookkeeping and arrays are already one NumPy multiply. `converter()` reuses Pint's own cached factor | BSD-3-Clause |

Every module also has `install()` / `uninstall()` (where it makes sense), which patch the upstream package itself so
that code built on it gets faster too: for example `chem_rs.pyvalem.install()` speeds up PyValem's `Reaction` and
`StatefulSpecies`, and `chem_rs.chemlib.install()` speeds up `Reaction.balance()` and `Combustion`.

### Additions beyond a straight port

| Module | New | Notes |
|---|---|---|
| `selfies` | `encoder_batch`, `decoder_batch` (`errors="raise"` or `"none"`), NumPy `batch_selfies_to_labels` | multi-threaded, GIL released |
| `molmass` | `batch_mass` | NumPy array of masses for many formulas |
| `pyvalem` | `parse_batch`, `batch_mass` | parallel parse returning real `Formula` objects |
| `chemlib` | `batch_molar_mass` | summed in chemlib's own atom order, so values match bit for bit |
| `mendeleev` | cached `element()`, `properties(ids, columns)` | a DataFrame of many elements × many columns in one call |
| `pint` | `converter(src, dst)` | a callable for hot loops, identical to `Quantity(x, src).to(dst).magnitude` |

### Validation

`tests/` (521 test cases) runs the installed upstream library and chem-rs on the same inputs and compares the
**complete observable result**: values, value types, key order, object identity where upstream shares objects,
exception types and messages, and log records.

| Library | Inputs | Compared |
|---|---|---|
| SELFIES | ~3,500 real molecules from the RDKit wheel's data files (canonical, Kekulé and random atom orders), plus fuzzed SELFIES | output strings, attribution, errors |
| molmass | random and real formulas, charges, isotopes, nested groups, malformed strings | every `Formula` property, spectrum peaks |
| periodictable | fuzzed formulas (about 70 % valid) | parsed structure, int/float types, density, errors |
| chemformula | fuzzed formulas with brackets, isotopes and noise | all properties and string formats |
| PyValem | 81 hand-picked edge cases and 6,000 fuzzed formulas (prefixes, isotopes, radicals, charges, malformed input) | every instance attribute, `repr`, `hash`, stoichiometric formulas; `Reaction` and `StatefulSpecies` after `install()` |
| chemlib | 10,000 fuzzed formulas, including newline and Unicode cases | parse result and key order; every `Element` attribute; molar mass bits |
| PySMILES | the RDKit corpus (3,528 SMILES), 2,400 randomly damaged SMILES (strict and non-strict, with logged warnings), 200 random graphs with arbitrary node keys | every node and edge attribute with its type, adjacency order, graph attributes, exceptions and log messages |
| mendeleev, Pint | all elements' main columns; 10 unit pairs incl. offset units | values (exact), errors |

### Benchmarks

Same inputs for both sides; upstream called the way its documentation shows. "Batch" uses all 4 cores of the test
machine (x86_64 cloud VM, Python 3.13). Minimum of 3 rounds. Reproduce with `python bench/run_benchmarks.py`;
raw numbers in [`bench/RESULTS.md`](bench/RESULTS.md).

| Library | Case | Size | Upstream | chem-rs (drop-in) | chem-rs batch | Speed-up | Speed-up, batch |
|---|---|---|---:|---:|---:|---:|---:|
| SELFIES | encoder | 1,000 SMILES | 192 ms | 5.54 ms | 2.26 ms | 35× | 85× |
| SELFIES | decoder | 1,000 SELFIES | 164 ms | 6.00 ms | 1.94 ms | 27× | 84× |
| molmass | `Formula(f).mass` | 998 formulas | 21.8 ms | 3.53 ms | 1.14 ms | 6× | 19× |
| molmass | isotope spectrum of C₁₀₀H₂₀₂ | 1 formula | 917 µs | 26.6 µs | – | 34× | – |
| periodictable | `formula(f)` | 998 formulas | 320 ms | 9.18 ms | – | 35× | – |
| chemformula | `ChemFormula(f).formula_weight` | 998 formulas | 429 ms | 5.20 ms | – | 82× | – |
| PyValem | `Formula(f)` | 998 formulas | 343 ms | 5.53 ms | 4.52 ms | 62× | 76× |
| chemlib | `Compound(f).molar_mass()` | 50 formulas | 1.60 s | 3.09 ms | 143 µs | 518× | 11,203× |
| PySMILES | `read_smiles` | 500 SMILES | 1.23 s | 196 ms | – | 6× | – |
| Pint | scalar kJ/mol → kcal/mol | 10,000 values | 915 ms | 422 µs | – | 2,169× | – |
| mendeleev | `element(sym)` after the first call | 5 elements | 543 ms | 1.06 µs | – | cache hit | – |

The chemlib, mendeleev and Pint numbers come from removing repeated work (a pandas lookup per atom, an ORM query
per call, unit bookkeeping per scalar), not from Rust arithmetic, and are labelled that way above. PySMILES gains
less because the result has to be a networkx graph: building it is now most of the remaining time.

### Install

```bash
pip install maturin
maturin develop --release     # from the repository root
```

Each module imports its upstream library, so install the ones you use (`pip install selfies molmass pysmiles ...`).

### Roadmap

Batch 1 is this release. Batches 2–6 (mass spectrometry and NMR, electrochemistry, quantum-chemistry tooling,
materials, biomolecules and free energy, pure-Python cheminformatics) are planned in the project roadmap.
GPL and LGPL ports will ship as separate wheels so that this one stays permissively licensed.

### Licence

chem-rs is dual-licensed under MIT or Apache-2.0, at your option. Ported code keeps its upstream licence; see the
`license` field of each crate and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

---

## 中文

chem-rs 把开源 Python 化学库里最耗时的部分移植到 Rust，再通过 PyO3 提供回 Python。
每个 `chem_rs.<库名>` 模块都是**原位替换**：名字、参数与上游一致，结果也一致，连值的类型、字典键顺序和异常信息都相同。
上游行为依赖 CPython 或 networkx 内部细节的地方（集合迭代顺序、字典顺序、匹配算法的平局处理），我们是逐位复刻，而不是近似。
Rust 路径覆盖不到的输入一律交回上游库处理，所以调用方除了速度以外看不到任何差别。

### 第 1 批：元素、化学式、单位、线性表示法

| 上游库（测试版本） | Python 模块 | 在 Rust 中运行的部分 | 上游许可 |
|---|---|---|---|
| SELFIES 2.2.0 | `chem_rs.selfies` | 编码与解码（含凯库勒化；模拟 CPython `set.pop` 顺序以选出同一个凯库勒结构）、约束、`split_selfies`、`len_selfies`、标签编码 | Apache-2.0 |
| molmass 2026.11.1 | `chem_rs.molmass` | 化学式解析、质量、组成、Hill 式、同位素分布（稠密卷积） | BSD-3-Clause |
| periodictable 2.1.0 | `chem_rs.periodictable` | pyparsing 化合物语法，按相同的空白、有序选择、不回溯语义重放 | 公共领域 |
| chemformula 1.5.1 | `chem_rs.chemformula` | 清洗、括号展开、元素计数 | MIT |
| PyValem 3.1.0 | `chem_rs.pyvalem` | pyparsing 化学式语法（前缀、同位素、自由基、电荷、括号片段）以及全部属性构建 | Apache-2.0 |
| chemlib 2.2.4 | `chem_rs.chemlib` | 双正则化学式解析（保留原有怪癖）；元素属性只从 chemlib 的表里读一次，不再对每个*原子*做一次 pandas 布尔掩码查询 | MIT |
| PySMILES 2.1.1 | `chem_rs.pysmiles` | `correct_aromatic_rings`：networkx 的带花最大权匹配、双连通分量、环基、有界简单环搜索，连同 CPython 集合槽位顺序、元组哈希和 networkx 子图视图迭代规则，保证得到同一个匹配和同一组环 | Apache-2.0（networkx：BSD-3-Clause） |
| mendeleev 1.4.0 | `chem_rs.mendeleev` | 不需要 Rust：每次 `element()` 的 200 ms 是 SQLAlchemy 加载约 19,000 行 ORM 数据，进程内缓存即可消除 | MIT |
| Pint 0.24.4 | `chem_rs.pint` | 不需要 Rust：标量换算的开销是 Python 对象簿记，数组换算本来就是一次 NumPy 乘法；`converter()` 复用 Pint 自己缓存的换算因子 | BSD-3-Clause |

各模块大多提供 `install()` / `uninstall()`，直接给上游包打补丁，让建立在它之上的代码一起变快，例如
`chem_rs.pyvalem.install()` 会加速 PyValem 的 `Reaction` 和 `StatefulSpecies`，`chem_rs.chemlib.install()` 会加速 `Reaction.balance()` 和 `Combustion`。

### 新增功能

`selfies` 的多线程批量编解码与 NumPy 标签矩阵；`molmass`、`pyvalem`、`chemlib` 的批量质量接口（chemlib 的批量结果按其原子顺序累加，逐位一致）；
`pyvalem.parse_batch` 并行返回真正的 `Formula` 对象；`mendeleev.properties()` 一次取多元素 × 多列；`pint.converter()` 供热循环使用。

### 验证

`tests/`（521 个测试用例）在同样的输入上分别调用已安装的上游库和 chem-rs，比较**全部可观察结果**：数值、类型、键顺序、
上游共享对象时的对象身份、异常类型与信息、日志记录。语料包括 RDKit wheel 自带数据中的约 3,500 个真实分子（规范、凯库勒式、随机原子顺序）、
数千个随机生成与随机破坏的化学式和 SMILES（严格与非严格模式），以及节点编号任意的随机图。

### 基准

见上方英文表格（同一组输入；“批量”使用测试机全部 4 个核心；取 3 轮最小值；用 `python bench/run_benchmarks.py` 复现）。
chemlib、mendeleev、Pint 的加速来自去掉重复工作（每个原子一次 pandas 查询、每次调用一次 ORM 查询、每个标量一次单位簿记），
不是来自 Rust 运算，表中已如实标注。PySMILES 加速较小，是因为结果必须是 networkx 图，构建这个图现在占了剩余时间的大部分。

### 安装

```bash
pip install maturin
maturin develop --release     # 在仓库根目录执行
```

### 路线图与许可

本次发布为第 1 批；第 2–6 批（质谱与核磁、电化学、量化工具、材料、生物大分子与自由能、纯 Python 化学信息学）见项目路线图。
GPL/LGPL 的移植会放进独立 wheel，本 wheel 始终保持宽松许可。chem-rs 以 MIT 或 Apache-2.0 双许可发布（任选其一）；移植代码保留上游许可，
见各 crate 的 `license` 字段与 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。

维护者：**Fe（[@FelixJiashengFu](https://github.com/FelixJiashengFu)）**。
