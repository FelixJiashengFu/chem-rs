# chem-rs 使用指南

[English](USER-GUIDE.md) · **简体中文** · [项目首页](../README.zh-CN.md)

以下示例使用本地内存中的输入。依赖命令注明用于对照的版本，对照环境为 Python 3.13。安装各节所需的依赖后，在新的 Python 进程中运行该节代码。 [库目录](LIBRARIES.md)

## 从仓库安装

在仓库根目录创建独立的 Python 3.10 或更新版本环境，并将 Rust 工具链加入 `PATH`。工作区清单注明所需的 Rust 版本。个别上游包可能要求更新版本的 Python。 [Python 包配置](../pyproject.toml) · [Rust 工作区](../Cargo.toml)

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
python -c "import chem_rs; print(chem_rs.__version__)"
```

Windows PowerShell 可通过 `./.venv/Scripts/Activate.ps1` 激活环境。离线安装时，在目标兼容的环境里先构建 wheel，同时准备其依赖的 wheel。

```bash
python -m pip install maturin
python -m maturin build --release --locked --out dist
```

基础安装提供 Rust 扩展，并声明 NumPy 依赖。下文的 MS-Numpress 独立示例只需基础安装。其他 `chem_rs.<library>` 模块会按需导入上游的类、校验函数、数据表或回退实现。例如，`chem_rs.molmass` 依赖发行包 `molmass`，`chem_rs.impedance` 依赖发行包 `impedance`。

## 选择接入方式

| 接入方式 | 适用场景 | 示例 |
| --- | --- | --- |
| 导入适配模块 | 调用处可以改动，希望使用兼容上游的类或函数。 | `from chem_rs.molmass import Formula` |
| 调用批处理函数 | 能聚合输入，并将输出保存为列表或 NumPy 数组。 | `molmass.batch_mass(formulas)` |
| 为上游启用补丁 | 现有流程调用了 `install()` 所覆盖的上游入口。 | 调用 `XRDCalculator` 前运行 `chem_rs.pymatgen.install()` |

`install()` 会替换当前 Python 进程中的部分属性。通过 `from package import name` 提前绑定的名称可能仍指向原来的实现。建议在应用启动时启用补丁，然后再创建工作线程或导入缓存了这些名称的调用方。做临时对照时，用 `try/finally` 调用相应的 `uninstall()`，可参考下文的衍射示例。

与每一行批处理结果一起保存原始行标识，方便回溯。对大型任务，根据内存选定批次大小，分别测量逐条调用和批处理的耗时。

### 通过主题包启用多项补丁

可从源码安装的 `spectra-rs`、`cryst-rs` 和 `qc-rs` 按领域整理同一套 `chem_rs` 适配模块。安装所需的上游发行包后，用 `install_all()` 启用可用的补丁，并查看已激活的模块名。下例从仓库安装核心包、光谱主题包和一个上游目标。

```bash
python -m pip install . ./packages/spectra-rs "impedance==1.7.1"
```

```python
import spectra_rs
from impedance.models.circuits import fitting
from spectra_rs import impedance

original = fitting.wrapCircuit
active = spectra_rs.install_all()
try:
    assert "impedance" in active
    assert fitting.wrapCircuit is impedance.wrapCircuit
finally:
    spectra_rs.uninstall_all()
assert fitting.wrapCircuit is original
```

返回的模块名取决于已安装的上游发行包。缺少某模块的主上游包时会跳过该模块。其他导入错误会在启用补丁前报告。单个补丁的生命周期可以交给独立模块或所属主题包管理。 [主题包目录](../packages/) · [补丁组测试](../tests/test_patch_group.py)

## 计算平均质量和单同位素质量

```bash
python -m pip install "molmass==2026.11.1"
```

单个化学式可以通过 `Formula` 查看组成，多个已知化学式可通过 `batch_mass` 一次计算。平均质量使用原子量表。单同位素质量对每种元素使用丰度最高的同位素，显式标记同位素时则使用指定的同位素。示例中的化学式均为中性分子，分子质量的 Da 数值等于其以 g/mol 表示的摩尔质量。

```python
import numpy as np
from chem_rs import molmass

formulas = ["H2O", "CO2", "C6H12O6"]
average = molmass.batch_mass(formulas)
monoisotopic = molmass.batch_mass(formulas, monoisotopic=True)

np.testing.assert_allclose(average, [18.0153, 44.0096, 180.156], rtol=0, atol=0.01)
np.testing.assert_allclose(monoisotopic, [18.010565, 43.989829, 180.063388],
                           rtol=0, atol=1e-6)
for formula, mass in zip(formulas, average):
    print(f"{formula:8s} {mass:9.3f}")

water = molmass.Formula("H2O")
print(water.composition())
```

前三行约为 18.015、44.010 和 180.156。无效输入按 `molmass.Formula` 的行为抛出异常。把组成导出给其他库时，一并保留元素计数、电荷和同位素标签。 [适配模块与 API](../python/chem_rs/molmass.py) · [对照测试](../tests/test_molmass.py)

## 批量将 SMILES 转成 SELFIES

```bash
python -m pip install "selfies==2.2.0"
```

用 `errors="none"` 为无效 SMILES 保留输出位置，再带着原始行标识进行解码或生成标记序列。

```python
from chem_rs import selfies

records = [("water", "O"), ("ethanol", "CCO"), ("bad-row", "C(")]
encoded = selfies.encoder_batch((smiles for _, smiles in records), errors="none")
assert encoded == ["[O]", "[C][C][O]", None]

valid = [(key, value) for (key, _), value in zip(records, encoded) if value is not None]
decoded = selfies.decoder_batch(value for _, value in valid)
assert list(zip((key for key, _ in valid), decoded)) == [
    ("water", "O"),
    ("ethanol", "CCO"),
]

vocabulary = {"[nop]": 0, "[C]": 1, "[O]": 2}
labels = selfies.batch_selfies_to_labels(
    [value for _, value in valid], vocabulary, pad_to_len=3
)
assert labels.tolist() == [[2, 0, 0], [1, 1, 2]]
```

默认的 `errors="raise"` 适用于希望遇到无效记录就停止的任务。将词表和语义约束一并写入数据集元数据。示例在新进程中使用默认约束。 [适配模块与 API](../python/chem_rs/selfies.py) · [对照测试](../tests/test_selfies.py)

## 复用单位换算

```bash
python -m pip install "Pint==0.24.4"
```

先创建转换器，再传入纯数值。乘法型换算复用 Pint 的换算因子。摄氏度与开尔文之间有偏移，由 Pint 的单位注册表处理。

```python
import numpy as np
import pint as upstream
from chem_rs import pint

registry = upstream.UnitRegistry()
kj_to_kcal = pint.converter("kJ/mol", "kcal/mol", ureg=registry)
kelvin = pint.converter("degC", "K", ureg=registry)

np.testing.assert_allclose(kj_to_kcal(np.array([0.0, 4.184, 8.368])),
                           [0.0, 1.0, 2.0])
assert kelvin(25.0) == 298.15
```

返回值是目标单位下的数值。涉及自定义单位时，复现实验需要使用相同的注册表配置。 [适配模块与 API](../python/chem_rs/pint.py) · [对照测试](../tests/test_mendeleev_pint.py)

## 扫描等效电路参数

```bash
python -m pip install "impedance==1.7.1"
```

参数矩阵每行对应一组参数，所有行共用以 Hz 表示的频率轴。电阻与电容串联时，阻抗实部等于电阻值，虚部为 `-1 / (2π f C)`。

```python
import numpy as np
from chem_rs import impedance

f_hz = np.array([10.0, 100.0, 1000.0])
params = np.array([[10.0, 1e-5], [20.0, 2e-5]])  # ohms, farads
z = impedance.simulate("R0-C0", params, f_hz)
assert z.shape == (2, 3)

expected = params[:, :1] - 1j / (2 * np.pi * f_hz * params[:, 1:])
np.testing.assert_allclose(z, expected, rtol=1e-12)
print(np.round(z[0], 3))
```

第一组参数给出的阻抗约为 `[10.-1591.549j, 10.-159.155j, 10.-15.915j]` Ω。已有参数可用 `simulate` 评估。需要从数据估计参数时，使用 `circuit_fit`。 [适配模块与 API](../python/chem_rs/impedance.py) · [对照测试](../tests/test_impedance.py)

## 归一化与积分光谱

`chem_rs.spectra` 使用 NumPy，可处理单条光谱或共用同一严格递增横轴的一批光谱，最后一维存放采样点。`normalize_intensity` 默认除以峰高的最大绝对值。若传入横轴 `x` 并指定 `method="area"`，则除以带符号的梯形积分面积。归一化分母为零时会抛出 `ValueError`。

`integrate_intensity` 可以对整条光谱或采样范围内的区间积分，并在区间端点线性插值。`baseline="linear"` 从信号中减去两端点连成的直线，适合做局部背景扣除。积分的单位等于信号单位乘以横轴单位。

```python
import numpy as np
from chem_rs import spectra

wavelength_nm = [400, 410, 420]
signal = [2, 5, 2]
unit_area = spectra.normalize_intensity(signal, method="area", x=wavelength_nm)
np.testing.assert_allclose(spectra.integrate_intensity(wavelength_nm, unit_area), 1.0)
area = spectra.integrate_intensity(wavelength_nm, signal, bounds=(405, 415), baseline="linear")
np.testing.assert_allclose(area, 7.5)
```

## 校正光谱基线

```bash
python -m pip install "chemotools==0.5.0"
```

矩阵每行对应一条光谱，每列对应规则采样轴上的一个位置。下例在同一斜坡背景上分别叠加两个高度不同的峰，比较带状求解器的非对称最小二乘校正与上游实现。

```python
import numpy as np
from chemotools.baseline import AsLs as UpstreamAsLs
from chem_rs.chemotools import AsLs

x = np.linspace(0, 1, 256)
peak = np.exp(-((x - 0.4) / 0.035)**2)
background = 0.25 + 0.15 * x
spectra = np.stack([background + peak, background + 0.6 * peak])

kwargs = dict(lam=1e4, penalty=0.01, solver_type="banded")
corrected = AsLs(**kwargs).fit_transform(spectra)
reference = UpstreamAsLs(**kwargs).fit_transform(spectra)
assert corrected.shape == (2, 256)
np.testing.assert_allclose(corrected, reference, rtol=0, atol=1e-8)
assert np.argmax(corrected[0]) == np.argmax(peak)
```

在训练与测试流程中，用训练数据拟合估计器，再用 `transform` 处理相同采样网格上的新数据。另存原始采样轴，并检查参数选择会如何影响宽峰和弱信号。 [适配模块与 API](../python/chem_rs/chemotools.py) · [对照测试](../tests/test_chemotools.py)

## 按峰匹配比较质谱

```bash
python -m pip install "matchms==1.0.0"
```

根据已排序的 m/z 数组及其对应强度构造谱图。下例给两张强度分布相同的谱图加上微小 m/z 差，并检查匹配峰数。

```python
import numpy as np
from matchms import Spectrum
from chem_rs.matchms import CosineGreedy

intensities = np.array([1.0, 0.5, 0.25])
a = Spectrum(mz=np.array([50.0, 75.0, 100.0]), intensities=intensities,
             metadata={"precursor_mz": 150.0})
b = Spectrum(mz=np.array([50.01, 75.01, 100.01]), intensities=intensities,
             metadata={"precursor_mz": 150.0})

metric = CosineGreedy(tolerance=0.02, mz_power=0.0, intensity_power=1.0)
scores = metric.matrix([a, b], progress_bar=False)
np.testing.assert_array_equal(scores.to_array("matches"), [[3, 3], [3, 3]])
np.testing.assert_allclose(scores.to_array("score"), np.ones((2, 2)), atol=1e-12)
```

按仪器和预处理方式选择容差。给 `matrix(references, queries)` 传入两个列表时，得到矩形结果。稠密结果的空间需求随两个列表长度之积增长。 [适配模块与 API](../python/chem_rs/matchms.py) · [对照测试](../tests/test_matchms.py)

## 计算肽质量和理论碎片

```bash
python -m pip install "pyteomics==5.0.2"
```

二肽 AG 和 GA 含有相同残基，中性分子的质量相同。两者的 b、y 碎片系列反映了不同的残基顺序。需要离子质荷比 m/z 时传入 `charge`。

```python
import numpy as np
from chem_rs.pyteomics import calculate_mass_batch, fragment_series

peptides = ["AG", "GA", "GG"]
neutral = calculate_mass_batch(peptides)
singly_protonated = calculate_mass_batch(peptides, charge=1)
np.testing.assert_allclose(neutral, [146.069142, 146.069142, 132.053492],
                           rtol=0, atol=1e-6)
np.testing.assert_allclose(singly_protonated, [147.076419, 147.076419, 133.060769],
                           rtol=0, atol=1e-6)

ag = fragment_series("AG", ion_types=("b", "y"), maxcharge=1)
ga = fragment_series("GA", ion_types=("b", "y"), maxcharge=1)
assert ag["b"]["b1+"] > ga["b"]["b1+"]
assert ag["y"]["y1+"] < ga["y"]["y1+"]
```

导出理论质谱时，同时保留电荷、碎片系列、残基质量表和修饰表示法。本例采用默认质量表和未修饰的序列。 [适配模块与 API](../python/chem_rs/pyteomics.py) · [对照测试](../tests/test_pyteomics.py)

## 编解码 MS-Numpress 数组

本节只需基础 `chem-rs` 安装。线性预测以定点量化存储 m/z 轴等平滑变化的数据。PIC 适用于可表示范围内的非负整数计数。

```python
import numpy as np
from chem_rs import numpress

mz = np.array([100.0, 100.125, 100.25, 100.375])
payload = numpress.encode_linear(mz)
assert payload.dtype == np.uint8
np.testing.assert_allclose(numpress.decode_linear(payload.tobytes()), mz,
                           rtol=0, atol=1e-6)

counts = [0, 0, 5, 12, 0, 100]
np.testing.assert_array_equal(numpress.decode_pic(numpress.encode_pic(counts)), counts)
```

要将 Rust 编解码用于 mzML，安装 `pymzml`，并在使用 `pymzml.run.Reader` 打开文件前调用 `chem_rs.pymzml.install()`。补丁处理 Numpress 数组，XML、base64 和文件访问仍由读取器负责。 [编解码适配模块](../python/chem_rs/numpress.py) · [pymzML 适配模块](../python/chem_rs/pymzml.py) · [往返与 mzML 测试](../tests/test_numpress.py)

## 模拟核磁共振跃迁

```bash
python -m pip install "nmrsim==0.7.1"
```

为每个自旋系统传入以 Hz 表示的频率偏移量和 n × n 耦合矩阵。两个不耦合的自旋在输入频率处产生重合的跃迁。两个有标量耦合的自旋在各自的共振附近出现分裂。

```python
import numpy as np
from chem_rs.nmrsim import qm_spinsystem_batch

v = [100.0, 200.0]
uncoupled = [[0.0, 0.0], [0.0, 0.0]]
coupled = [[0.0, 7.0], [7.0, 0.0]]
a, b = qm_spinsystem_batch([(v, uncoupled), (v, coupled)])
frequencies, intensities = np.asarray(a).T
positions, groups = np.unique(frequencies, return_inverse=True)
np.testing.assert_allclose(positions, [100.0, 200.0], rtol=0, atol=1e-9)
np.testing.assert_allclose(np.bincount(groups, weights=intensities), [1.0, 1.0],
                           rtol=0, atol=1e-9)
assert len(b) == 4
assert abs(sum(intensity for _, intensity in b) - 2.0) < 1e-9
```

默认返回由 `(频率, 强度)` 组成的离散跃迁序列。绘图时可另行应用线宽模型。频率重合时，比较合计强度。 [适配模块与 API](../python/chem_rs/nmrsim.py) · [对照测试](../tests/test_nmrsim.py)

## 验证溶剂可及表面积

```bash
python -m pip install "morfeus-ml==0.8.0"
```

在以 Å 表示的笛卡尔坐标中放置两个半径相同的原子。原子相距足够远时，溶剂可及表面积为两个球的表面积之和。每个球的半径为原子半径加探针半径。缩短原子间距离会遮挡两个球面的一部分。

```python
import numpy as np
from chem_rs.morfeus import SASA

radius = 1.7
probe = 1.4
elements = ["C", "C"]
settings = dict(radii=[radius, radius], probe_radius=probe)
far = SASA(elements, [[0, 0, 0], [12, 0, 0]], **settings)
near = SASA(elements, [[0, 0, 0], [3, 0, 0]], **settings)

np.testing.assert_allclose(far.area, 8 * np.pi * (radius + probe)**2, rtol=1e-12)
assert 0 < near.area < far.area
np.testing.assert_allclose(sum(near.atom_areas.values()), near.area, rtol=1e-12)
print(f"{far.area:.2f} → {near.area:.2f} square angstroms")
```

使用指定的 MORFEUS 版本，间距较远的一组面积约为 241.53 Å²，较近的一组约为 179.16 Å²。对分子结构计算面积时，结果取决于坐标、原子半径、探针和表面采样密度。 [适配模块与 API](../python/chem_rs/morfeus.py) · [对照测试](../tests/test_morfeus.py)

## 换算衍射峰角度和晶面间距

`chem_rs.diffraction` 对实测或模拟峰位应用布拉格定律 `nλ = 2d sin(θ)`。输入 **2θ 的度数**，波长和晶面间距使用相同的长度单位。例如，波长用 Å 时，输出的晶面间距也用 Å。默认衍射级次为 1，NumPy 广播支持一次传入多个波长或峰位。

```python
import numpy as np
from chem_rs import diffraction

angles = np.array([30.0, 60.0])
spacings = diffraction.d_spacing(angles, wavelength=1.54)
np.testing.assert_allclose(spacings, [2.9750515, 1.54], atol=1e-7)
np.testing.assert_allclose(diffraction.two_theta(spacings, wavelength=1.54), angles)
```

换算使用你提供的波长和级次。晶面指数标定和衍射峰强度模拟需要各自的计算。 [国际晶体学联合会：布拉格定律](https://dictionary.iucr.org/Bragg%27s_law)

## 比较启用补丁前后的衍射图

```bash
python -m pip install "pymatgen==2026.10.24"
```

用分数坐标建立理想岩盐结构，在相同设置下计算粉末衍射图。补丁加速对等效米勒指数族的归组过程。

```python
import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Lattice, Structure
from chem_rs import pymatgen as fast

nacl = Structure.from_spacegroup(
    "Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]]
)
calculator = XRDCalculator(wavelength="CuKa")
reference = calculator.get_pattern(nacl)
fast.install()
try:
    result = calculator.get_pattern(nacl)
finally:
    fast.uninstall()

assert len(result.x) > 0
np.testing.assert_array_equal(result.x, reference.x)
np.testing.assert_array_equal(result.y, reference.y)
assert result.hkls == reference.hkls
print(np.round(result.x[:2], 2))
```

在这些设置下，前两个 2θ 位置约为 27.39° 和 31.73°。此理想图谱可用于基本验证。仪器展宽和实验背景有各自的来源。 [适配模块与 API](../python/chem_rs/pymatgen.py) · [对照测试](../tests/test_pymatgen_matminer.py)

## 对平衡后的时间序列降采样

```bash
python -m pip install "pymbar==4.0.3"
```

先通过 `detect_equilibration` 估计起点和统计低效因子，再对保留的尾段降采样。`subsample_correlated_data` 返回相对于传入数组的索引。

```python
import numpy as np
from pymbar import timeseries
from chem_rs import pymbar

rng = np.random.default_rng(11)
trace = np.r_[np.linspace(6.0, 0.0, 80), rng.normal(size=320)]
start, g, effective = pymbar.detect_equilibration(trace, nskip=5)
assert (start, g, effective) == timeseries.detect_equilibration(trace, nskip=5)

relative = pymbar.subsample_correlated_data(trace[start:], g=float(g))
frames = start + np.asarray(relative)
assert len(frames) > 0
assert frames[0] == start and frames[-1] < len(trace)
print(f"start={start}, g={g:.3f}, kept={len(frames)}")
```

该示例在对照环境中得到起始索引 70，保留 330 帧。保留原始轨迹及其筛选设置。检测依据是传入的观测量，可对其他相关观测量重复运行。加速范围为 PyMBAR 时间序列方法，也可通过 `pymbar.install()` 接入受支持的 alchemlyb 调用。 [适配模块与 API](../python/chem_rs/pymbar.py) · [对照测试](../tests/test_pymbar.py)

## 排查问题与复现实验

| 现象 | 排查方式 |
| --- | --- |
| 缺少上游依赖 | 在运行环境中执行 `python -m pip show <发行包名>`。PyPI 发行名和导入名可能不同，例如 `jarvis-tools` 和 `jarvis`。 |
| 无法导入 `chem_rs._core` | 执行 `python -m pip show chem-rs`，从源码构建安装或使用匹配的 wheel。只把 `python/` 加入 `PYTHONPATH` 无法生成原生扩展。 |
| 仅某个终端能构建 | 在两个终端比较 `python -m pip --version`、`rustc --version`、`cargo --version`。原生扩展需要安装到运行任务的解释器。 |
| 补丁未作用到调用方 | 先启用补丁，再让调用方导入补丁目标。重启 notebook 内核或工作进程，清除之前绑定的名称。 |
| 对照测试显示跳过 | 用 `pytest -ra` 查找缺失依赖。安装该测试所需的上游版本后重跑。依赖冲突时为相关测试创建单独环境。 |
| 批量输出占用内存过多 | 按输入分批并保留输出顺序。稠密两两得分矩阵可拆为更小的矩形块。 |
| 批量运行耗时波动 | 记录 CPU、Python、NumPy、上游版本、线程数和输入规模。若要固定 Rust 线程数，在启动 Python 前设置 `RAYON_NUM_THREADS`。比较稳定耗时前，先预热上游 JIT。 |

安装相应依赖和 `pytest` 后，运行对应功能的对照测试。例如电路功能可运行 `python -m pytest -ra tests/test_impedance.py`。基准脚本和历史结果见 [bench/](../bench/)。提交问题时附上导入路径、输入形状与类型、包版本、最小输入，以及可得的上游结果。
