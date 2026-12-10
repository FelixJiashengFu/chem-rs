# Chemistry ecosystem catalogue · 化学生态目录

The 198 entries below preserve the project's original ecosystem survey. The last two columns describe each upstream project. The status column shows the scope of `chem-rs` where an integration exists. The classification is historical, and the selected performance cases are documented separately. [Reproducing benchmarks](BENCHMARKS.md)

下表保留项目最初考察的 198 个上游库。最后两列介绍上游功能，状态列标出 `chem-rs` 的集成方式。分级来自历史调研，项目的性能用例有独立的复现说明。[基准复现](BENCHMARKS.md)

| Tier | Project triage | 分级含义 | Entries |
|---|---|---|---:|
| A | candidates reviewed for integration or profiling | 评估集成或性能的候选库 | 57 |
| B | categorized as already compiled | 已有 C/C++/Fortran/Cython 等编译实现 | 43 |
| C | grouped as wrappers around existing implementations | 归为现有实现的封装 | 22 |
| D | grouped with machine learning and GPU-oriented tooling | 归为机器学习与 GPU 相关工具 | 22 |
| E | grouped with APIs, workflows and visualization tooling | 归为网络接口、工作流与可视化工具 | 30 |
| T | thermodynamics and kinetics, tracked in a related project | 热力学和动力学，参见关联项目 | 16 |
| X | categorized as already using Rust | 已有 Rust 实现 | 8 |

Tier A contains 20 upstream libraries with a Rust-backed API subset, including three in the separate copyleft distributions, 5 with Python optimizations, 1 indirect integration and 31 triage-only entries. The triage records include an unsuccessful CGRtools build. The thermodynamics and kinetics rows point to the related [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) project.

A 级中，20 个上游库有部分 Rust 加速接口，其中 3 个在独立的 Copyleft 发行包中。另有 5 个使用 Python 优化、1 个间接集成、31 个仅完成评估。评估条目包括当时未能构建的 CGRtools。热力学和动力学条目指向关联项目 [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs)。

## Compatibility evidence · 兼容性验证范围

The comparison tests exercise particular operations, input families and output attributes against upstream. The requirements files record the direct upstream versions used for parity checks and keep `xyz2graph` in a separate environment because its NetworkX range conflicts with `matchms`. [Reference versions](../tests/requirements-parity.txt) · [XYZ reference version](../tests/requirements-xyz2graph.txt)

对照测试按接口与输入类型检查上游结果。依赖清单记录用于验证的上游直接依赖版本。`xyz2graph` 和 `matchms` 对 NetworkX 的版本要求冲突，需使用独立环境。 [依赖版本](../tests/requirements-parity.txt) · [XYZ 环境](../tests/requirements-xyz2graph.txt)

| Workload | What the comparisons check | 对照项目 |
|---|---|---|
| SELFIES and PySMILES | Molecules from RDKit's bundled corpus, several SMILES orderings and malformed strings. SELFIES compares strings, attribution and exceptions. PySMILES compares graph attributes, adjacency order and diagnostic behavior. [SELFIES tests](../tests/test_selfies.py) · [PySMILES tests](../tests/test_pysmiles.py) | RDKit 分子样本、不同 SMILES 顺序与异常字符串。SELFIES 检查字符串、归因和异常，PySMILES 检查图属性、邻接顺序和诊断行为。 |
| Formula parsing | Random and targeted formulas, including applicable charges, isotopes, nested groups, whitespace and malformed strings. The tests inspect formula attributes, density handling, isotope peaks or errors according to the API. [molmass](../tests/test_molmass.py) · [periodictable](../tests/test_periodictable.py) · [chemformula](../tests/test_chemformula.py) · [PyValem](../tests/test_pyvalem.py) · [chemlib](../tests/test_chemlib.py) | 随机与边界化学式，包括适用的电荷、同位素、嵌套分组、空白和错误输入。按接口比较对象属性、密度、同位素谱峰或错误。 |
| Spectrum similarity and baselines | `matchms` checks match counts exactly and scores with a relative tolerance on random and tie-heavy spectra. `chemotools` compares corrected spectra, warm-start state and scikit-learn cloning. [matchms](../tests/test_matchms.py) · [chemotools](../tests/test_chemotools.py) | `matchms` 用随机谱和大量并列峰比较峰匹配数与相似度。`chemotools` 比较校正结果、热启动状态和 scikit-learn 克隆行为。 |
| NMR, impedance and MS codecs | NMR tests peak-list tolerance and broadened spectra for degenerate spin systems. Circuit tests cover built-in and custom elements, constants and fitting. MS-Numpress tests cover round trips, corrupt streams and an mzML read through pymzML. [nmrsim](../tests/test_nmrsim.py) · [impedance](../tests/test_impedance.py) · [numpress](../tests/test_numpress.py) | 核磁对照检查谱线容差及简并自旋体系的展宽谱。阻抗测试覆盖内置元件、自定义元件、常数和拟合。MS-Numpress 测试包括往返编码、异常码流和 pymzML 文件读取。 |
| Crystal and geometry analysis | JARVIS compares neighbor arrays, warnings and histogram distributions. The matminer and pymatgen tests compare RDF features, diffraction patterns and reflection families. The MORFEUS tests also compare sampled point masks, sphere attributes and tangent atoms. [JARVIS](../tests/test_jarvis.py) · [matminer/pymatgen](../tests/test_pymatgen_matminer.py) · [MORFEUS](../tests/test_morfeus.py) · [MORFEUS angles](../tests/test_morfeus_angles.py) | JARVIS 对照邻居数组、警告和直方图。matminer 和 pymatgen 对照 RDF 特征、衍射谱和反射族。MORFEUS 还检查采样点掩码、球面属性和相切原子。 |
| Time series and XYZ connectivity | pymbar checks equilibration, subsampling and autocorrelation on noise, drift, correlated and short series. xyz2graph checks bond identity, length and order, with examples near distance cutoffs. [pymbar](../tests/test_pymbar.py) · [xyz2graph](../tests/test_xyz2graph.py) | pymbar 使用噪声、漂移、相关时间序列和短序列检查平衡检测、子采样与自相关。xyz2graph 检查阈值附近的键、长度和顺序。 |

The original survey includes observations about additional bottlenecks. For example, it identified compiled neighbor searches in spglib and NumPy or file I/O in several unported libraries. Historical timings and the original triage are available in the repository snapshot. [November 2026 survey](https://github.com/FelixJiashengFu/chem-rs/blob/6e24c0e/README.md#libraries-at-a-glance)

## Cheminformatics & molecule handling · 化学信息学与分子处理

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [RDKit](https://pypi.org/project/rdkit/) | B | compiled · 已编译 | The standard open-source cheminformatics toolkit: SMILES, fingerprints, substructure search, descriptors, 2D/3D. | 最常用的开源化学信息学工具包：SMILES、指纹、子结构搜索、描述符、2D/3D 构象。 |
| [Open Babel](https://pypi.org/project/openbabel-wheel/) | B | compiled · 已编译 | Python bindings for Open Babel, converting between 100+ chemical file formats. | Open Babel 的 Python 绑定，可在 100 多种化学文件格式间转换。 |
| [Indigo](https://pypi.org/project/epam.indigo/) | B | compiled · 已编译 | EPAM's cheminformatics toolkit: molecules, reactions, rendering, InChI. | EPAM 出品的化学信息学工具包：分子、反应、绘图、InChI。 |
| [Datamol](https://pypi.org/project/datamol/) | C | wrapper · 薄封装 | Thin, friendly layer over RDKit for everyday molecular processing. | 基于 RDKit 的轻量易用封装，用于日常分子处理。 |
| [MolVS](https://pypi.org/project/molvs/) | C | wrapper · 薄封装 | Molecule validation and standardization (tautomers, charges, fragments). | 分子校验与标准化（互变异构、电荷、片段）。 |
| [ChEMBL Structure Pipeline](https://pypi.org/project/chembl_structure_pipeline/) | C | wrapper · 薄封装 | ChEMBL's protocol for standardizing and checking compound structures. | ChEMBL 官方的化合物结构标准化与检查流程。 |
| [Mordred](https://pypi.org/project/mordredcommunity/) | A | triage only · 仅完成评估 | Calculator for 1,800+ 2D/3D molecular descriptors (community-maintained fork). | 可计算 1800 多种 2D/3D 分子描述符（社区维护版）。 |
| [PaDELPy](https://pypi.org/project/padelpy/) | C | wrapper · 薄封装 | Python wrapper for the PaDEL-Descriptor software. | PaDEL-Descriptor 软件的 Python 封装。 |
| [scikit-fingerprints](https://pypi.org/project/scikit-fingerprints/) | C | wrapper · 薄封装 | Molecular fingerprints with a scikit-learn compatible API. | 兼容 scikit-learn 接口的分子指纹库。 |
| [Molfeat](https://pypi.org/project/molfeat/) | C | wrapper · 薄封装 | Hub of molecular featurizers, from fingerprints to pretrained embeddings. | 分子特征化工具集合，从指纹到预训练嵌入。 |
| [SELFIES](https://pypi.org/project/selfies/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.selfies`) | 100% robust string representation of molecules, popular for generative models. | 100% 有效的分子字符串表示法，常用于生成模型。 |
| [PySMILES](https://pypi.org/project/pysmiles/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.pysmiles`) | Lightweight SMILES reader/writer producing NetworkX graphs. | 轻量级 SMILES 读写库，输出 NetworkX 图。 |
| [Chython](https://pypi.org/project/chython/) | A | triage only · 仅完成评估 | Cheminformatics library for molecules and reactions (successor of CGRtools). | 面向分子与反应的化学信息学库（CGRtools 的后继）。 |
| [CGRtools](https://pypi.org/project/CGRtools/) | A | triage only · 仅完成评估 | Condensed Graphs of Reaction for reaction representation and processing. | 基于反应缩合图（CGR）的反应表示与处理。 |
| [RXNMapper](https://pypi.org/project/rxnmapper/) | C | wrapper · 薄封装 | Transformer-based atom mapping for chemical reactions. | 基于 Transformer 的化学反应原子映射。 |
| [RDChiral](https://pypi.org/project/rdchiral/) | C | wrapper · 薄封装 | Stereochemistry-aware reaction template application built on RDKit. | 基于 RDKit、考虑立体化学的反应模板应用。 |
| [py2opsin](https://pypi.org/project/py2opsin/) | C | wrapper · 薄封装 | Converts IUPAC names to structures via OPSIN. | 通过 OPSIN 把 IUPAC 名称转换为结构。 |
| [ChemDataExtractor 2](https://pypi.org/project/chemdataextractor2/) | C | wrapper · 薄封装 | Automatically extracts chemical data from scientific text and tables. | 从科技文献文本和表格中自动抽取化学数据。 |
| [useful_rdkit_utils](https://pypi.org/project/useful_rdkit_utils/) | C | wrapper · 薄封装 | Collection of handy RDKit helper functions by Pat Walters. | Pat Walters 整理的实用 RDKit 辅助函数集。 |
| [medchem](https://pypi.org/project/medchem/) | C | wrapper · 薄封装 | Medicinal-chemistry filters, structural alerts and rules. | 药物化学过滤器、结构警示与成药规则。 |
| [molbloom](https://pypi.org/project/molbloom/) | B | compiled · 已编译 | Bloom filters to quickly check if a molecule is purchasable (e.g. in ZINC). | 用布隆过滤器快速判断分子是否可购买（如 ZINC）。 |

## Quantum chemistry & electronic structure · 量子化学与电子结构

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [PySCF](https://pypi.org/project/pyscf/) | B | compiled · 已编译 | Python-based ab initio quantum chemistry: HF, DFT, MP2, CC, CASSCF and more. | 基于 Python 的从头算量子化学：HF、DFT、MP2、CC、CASSCF 等。 |
| [GPU4PySCF](https://pypi.org/project/gpu4pyscf-cuda12x/) | B | compiled · 已编译 | GPU acceleration for PySCF (CUDA 12). | PySCF 的 GPU 加速版（CUDA 12）。 |
| [Psi4](https://anaconda.org/conda-forge/psi4) | B | compiled · 已编译 | Open-source quantum chemistry suite with a Python front end. | 开源量子化学程序包，提供 Python 前端。 |
| [ASE](https://pypi.org/project/ase/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs_lgpl.ase`) | Atomic Simulation Environment: build, run and analyze atomistic calculations with many codes. | 原子模拟环境：搭建、运行与分析多种程序的原子尺度计算。 |
| [tblite](https://pypi.org/project/tblite/) | B | compiled · 已编译 | Light-weight tight-binding framework (GFN1/GFN2-xTB). | 轻量紧束缚计算框架（GFN1/GFN2-xTB）。 |
| [simple-dftd3](https://pypi.org/project/dftd3/) | B | compiled · 已编译 | DFT-D3 dispersion correction. | DFT-D3 色散校正。 |
| [dftd4](https://pypi.org/project/dftd4/) | B | compiled · 已编译 | DFT-D4 dispersion correction. | DFT-D4 色散校正。 |
| [geomeTRIC](https://pypi.org/project/geometric/) | A | triage only · 仅完成评估 | Geometry optimizer using translation-rotation internal coordinates. | 采用平移-转动内坐标的几何优化器。 |
| [PyBerny](https://pypi.org/project/pyberny/) | A | triage only · 仅完成评估 | Molecular geometry optimizer based on the Berny algorithm. | 基于 Berny 算法的分子结构优化器。 |
| [Sella](https://pypi.org/project/sella/) | A | triage only · 仅完成评估 | Saddle-point (transition state) and minimum optimizer for ASE. | 用于 ASE 的鞍点（过渡态）与极小点优化器。 |
| [pysisyphus](https://pypi.org/project/pysisyphus/) | A | triage only · 仅完成评估 | Reaction path, TS search and IRC toolkit interfacing many QC codes. | 反应路径、过渡态搜索与 IRC 工具，可调用多种量化程序。 |
| [autodE](https://anaconda.org/conda-forge/autode) | C | wrapper · 薄封装 | Automated reaction profile (TS) calculation. | 自动计算反应势能剖面（过渡态）。 |
| [cclib](https://pypi.org/project/cclib/) | A | triage only · 仅完成评估 | Parses and interprets output of computational chemistry programs. | 解析计算化学程序的输出文件。 |
| [QCElemental](https://pypi.org/project/qcelemental/) | A | triage only · 仅完成评估 | Periodic table, physical constants and molecule models for QC (MolSSI). | 量子化学用周期表、物理常数和分子模型（MolSSI）。 |
| [QCEngine](https://pypi.org/project/qcengine/) | E | web/workflow/vis · 网络/工作流/可视化 | Unified executor for many quantum chemistry programs (MolSSI). | 统一调用多种量子化学程序的执行器（MolSSI）。 |
| [Basis Set Exchange](https://pypi.org/project/basis_set_exchange/) | A | triage only · 仅完成评估 | Library and API for Gaussian basis sets in many formats. | 高斯基组库及接口，支持多种格式输出。 |
| [OpenFermion](https://pypi.org/project/openfermion/) | D | GPU ML | Quantum-computing algorithms for chemistry and materials. | 面向化学与材料的量子计算算法库。 |
| [Qiskit Nature](https://pypi.org/project/qiskit-nature/) | D | GPU ML | Qiskit module for quantum chemistry and physics simulations. | Qiskit 的量子化学与物理模拟模块。 |
| [PennyLane](https://pypi.org/project/pennylane/) | D | GPU ML | Quantum ML library with a quantum-chemistry (qchem) module. | 量子机器学习库，含量子化学（qchem）模块。 |
| [MORFEUS](https://pypi.org/project/morfeus-ml/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.morfeus`) | Steric and electronic descriptors (buried volume, Sterimol, cone angle...). | 立体与电子描述符（埋藏体积、Sterimol、锥角等）。 |
| [GoodVibes](https://pypi.org/project/goodvibes/) | A | triage only · 仅完成评估 | Quasi-harmonic thermochemistry corrections from QC output. | 根据量化输出做准谐振热化学校正。 |
| [IOData](https://pypi.org/project/qc-iodata/) | A | triage only · 仅完成评估 | Reads/writes many quantum chemistry file formats (HORTON ecosystem). | 读写多种量子化学文件格式（HORTON 生态）。 |
| [xtb-python](https://anaconda.org/conda-forge/xtb-python) | B | compiled · 已编译 | Python API for the xtb semiempirical tight-binding program. | xtb 半经验紧束缚程序的 Python 接口。 |

## Molecular dynamics & force fields · 分子动力学与力场

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [OpenMM](https://pypi.org/project/openmm/) | B | compiled · 已编译 | High-performance, GPU-accelerated molecular simulation toolkit. | 高性能、GPU 加速的分子模拟工具包。 |
| [OpenMMTools](https://pypi.org/project/openmmtools/) | C | wrapper · 薄封装 | Integrators, alchemical tools and samplers for OpenMM. | OpenMM 的积分器、炼金术工具与采样器。 |
| [OpenFF Toolkit](https://pypi.org/project/openff-toolkit/) | C | wrapper · 薄封装 | Open Force Field parametrization toolkit (conda recommended). | 开放力场（OpenFF）参数化工具包（建议 conda 安装）。 |
| [ParmEd](https://pypi.org/project/parmed/) | B | compiled · 已编译 | Converts and edits force-field parameter/topology files (Amber, GROMACS, CHARMM). | 转换和编辑力场拓扑与参数文件（Amber、GROMACS、CHARMM）。 |
| [GromacsWrapper](https://pypi.org/project/GromacsWrapper/) | C | wrapper · 薄封装 | Pythonic wrapper around GROMACS tools. | GROMACS 工具的 Python 封装。 |
| [LAMMPS (Python)](https://pypi.org/project/lammps/) | B | compiled · 已编译 | Python module for the LAMMPS molecular dynamics code. | LAMMPS 分子动力学程序的 Python 模块。 |
| [HOOMD-blue](https://anaconda.org/conda-forge/hoomd) | B | compiled · 已编译 | GPU-optimized particle simulation toolkit. | 面向 GPU 优化的粒子模拟工具包。 |
| [JAX MD](https://pypi.org/project/jax-md/) | D | GPU ML | Differentiable, hardware-accelerated molecular dynamics in JAX. | 基于 JAX 的可微、硬件加速分子动力学。 |
| [mBuild](https://anaconda.org/conda-forge/mbuild) | D | GPU ML | Hierarchical, component-based builder for molecular systems. | 层级化、组件式分子体系构建工具。 |
| [Foyer](https://anaconda.org/conda-forge/foyer) | D | GPU ML | Atom typing and force-field application via SMARTS rules. | 用 SMARTS 规则做原子类型识别并套用力场。 |
| [GMSO](https://anaconda.org/conda-forge/gmso) | D | GPU ML | General Molecular Simulation Object for flexible topologies. | 通用分子模拟对象，灵活表示拓扑。 |
| [PLUMED (Python)](https://pypi.org/project/plumed/) | B | compiled · 已编译 | Python interface to PLUMED for enhanced sampling. | PLUMED 增强采样的 Python 接口。 |
| [i-PI](https://pypi.org/project/ipi/) | C | wrapper · 薄封装 | Universal force engine for path-integral and advanced MD. | 用于路径积分及高级分子动力学的通用驱动器。 |
| [OpenPathSampling](https://pypi.org/project/openpathsampling/) | C | wrapper · 薄封装 | Path sampling (TPS/TIS) for rare events. | 用于稀有事件的路径采样（TPS/TIS）。 |
| [PDBFixer](https://pypi.org/project/pdbfixer/) | C | wrapper · 薄封装 | Fixes problems in PDB files (missing atoms, residues) for simulation. | 修复 PDB 文件问题（缺失原子、残基），为模拟做准备。 |

## Trajectory analysis & free energy · 轨迹分析与自由能

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [MDAnalysis](https://pypi.org/project/MDAnalysis/) | B | compiled · 已编译 | Reads and analyzes MD trajectories from virtually every engine. | 读取与分析几乎所有 MD 程序的轨迹。 |
| [MDTraj](https://pypi.org/project/mdtraj/) | B | compiled · 已编译 | Fast trajectory analysis: RMSD, secondary structure, distances. | 快速轨迹分析：RMSD、二级结构、距离等。 |
| [pytraj (AmberTools)](https://anaconda.org/conda-forge/ambertools) | B | compiled · 已编译 | Python front end to cpptraj (AmberTools). | AmberTools 中 cpptraj 的 Python 前端。 |
| [freud](https://pypi.org/project/freud-analysis/) | B | compiled · 已编译 | Fast analysis of particle simulations: RDF, order parameters, clustering. | 粒子模拟快速分析：RDF、序参量、聚类。 |
| [ProLIF](https://pypi.org/project/prolif/) | A | Python fast path · Python 快速路径 (`chem_rs.prolif`) | Protein-ligand interaction fingerprints from MD or docking. | 从 MD 或对接结果生成蛋白-配体相互作用指纹。 |
| [deeptime](https://pypi.org/project/deeptime/) | B | compiled · 已编译 | Markov state models, TICA, VAMPnets for dynamics analysis. | 马尔可夫状态模型、TICA、VAMPnets 等动力学分析。 |
| [pymbar](https://pypi.org/project/pymbar/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.pymbar`) | MBAR/BAR estimators for free energies. | MBAR/BAR 自由能估计。 |
| [alchemlyb](https://pypi.org/project/alchemlyb/) | A | indirect integration · 间接集成 (`chem_rs.pymbar`) | Standardized alchemical free-energy analysis. | 标准化的炼金术自由能分析。 |
| [LiPyphilic](https://pypi.org/project/lipyphilic/) | X | ships Rust · 已含 Rust | Analysis tools for lipid membrane simulations. | 脂质膜模拟分析工具。 |

## Materials science & crystallography · 材料科学与晶体学

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [pymatgen](https://pypi.org/project/pymatgen/) | A | Python fast path · Python 快速路径 (`chem_rs.pymatgen`) | Materials analysis: structures, phase diagrams, electronic structure, I/O for VASP etc. | 材料分析：结构、相图、电子结构、VASP 等输入输出。 |
| [spglib](https://pypi.org/project/spglib/) | B | compiled · 已编译 | Finds and handles crystal symmetries (space groups). | 晶体对称性（空间群）识别与处理。 |
| [SeeK-path](https://pypi.org/project/seekpath/) | A | triage only · 仅完成评估 | Standardized k-point paths for band structures. | 能带结构的标准化 k 点路径。 |
| [phonopy](https://pypi.org/project/phonopy/) | B | compiled · 已编译 | Phonon calculations from first principles. | 第一性原理声子计算。 |
| [matminer](https://pypi.org/project/matminer/) | A | Python fast path · Python 快速路径 (`chem_rs.matminer`) | Data mining and featurization for materials. | 材料数据挖掘与特征化。 |
| [PyXtal](https://pypi.org/project/pyxtal/) | A | triage only · 仅完成评估 | Random crystal structure generation with symmetry constraints. | 按对称性约束随机生成晶体结构。 |
| [gemmi](https://pypi.org/project/gemmi/) | B | compiled · 已编译 | Macromolecular crystallography library: CIF/mmCIF/PDB, maps, symmetry. | 大分子晶体学库：CIF/mmCIF/PDB、电子密度图、对称性。 |
| [PyCifRW](https://pypi.org/project/PyCifRW/) | B | compiled · 已编译 | Reads and writes CIF (Crystallographic Information File). | 读写 CIF 晶体学信息文件。 |
| [diffpy.structure](https://pypi.org/project/diffpy.structure/) | A | triage only · 仅完成评估 | Crystal structure container and parsers (DiffPy). | 晶体结构容器与解析器（DiffPy 项目）。 |
| [xrayutilities](https://pypi.org/project/xrayutilities/) | B | compiled · 已编译 | X-ray diffraction data analysis and simulation. | X 射线衍射数据分析与模拟。 |
| [pyFAI](https://pypi.org/project/pyFAI/) | B | compiled · 已编译 | Fast azimuthal integration of 2D diffraction images. | 二维衍射图像的快速方位角积分。 |
| [JARVIS-Tools](https://pypi.org/project/jarvis-tools/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.jarvis`) | NIST JARVIS toolkit for materials data and simulations. | NIST JARVIS 材料数据与模拟工具包。 |
| [icet](https://pypi.org/project/icet/) | B | compiled · 已编译 | Cluster expansions for alloys. | 合金的团簇展开。 |
| [hiPhive](https://pypi.org/project/hiphive/) | A | triage only · 仅完成评估 | Force constants for anharmonic lattice dynamics. | 非谐晶格动力学的力常数拟合。 |
| [sumo](https://pypi.org/project/sumo/) | A | triage only · 仅完成评估 | Publication-quality band structure and DOS plotting. | 出版级能带与态密度绘图。 |
| [PyProcar](https://pypi.org/project/pyprocar/) | A | triage only · 仅完成评估 | Band structure and Fermi surface analysis. | 能带结构与费米面分析。 |
| [BoltzTraP2](https://pypi.org/project/BoltzTraP2/) | B | compiled · 已编译 | Transport properties from band structures (Boltzmann theory). | 基于能带用玻尔兹曼理论计算输运性质。 |
| [DScribe](https://pypi.org/project/dscribe/) | B | compiled · 已编译 | Structural descriptors: SOAP, ACSF, MBTR, Coulomb matrix. | 结构描述符：SOAP、ACSF、MBTR、库仑矩阵。 |

## Machine learning & ML potentials · 机器学习与机器学习势

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [DeepChem](https://pypi.org/project/deepchem/) | D | GPU ML | Deep learning for chemistry, drug discovery and materials. | 面向化学、药物发现与材料的深度学习。 |
| [Chemprop](https://pypi.org/project/chemprop/) | D | GPU ML | Message-passing neural networks for molecular property prediction. | 用于分子性质预测的消息传递神经网络。 |
| [DGL-LifeSci](https://pypi.org/project/dgllife/) | D | GPU ML | Graph neural networks for life science on DGL. | 基于 DGL 的生命科学图神经网络。 |
| [TorchDrug](https://pypi.org/project/torchdrug/) | D | GPU ML | PyTorch platform for drug discovery ML. | 基于 PyTorch 的药物发现机器学习平台。 |
| [PyTDC](https://pypi.org/project/PyTDC/) | D | GPU ML | Therapeutics Data Commons: datasets and benchmarks for drug ML. | 治疗数据共享库：药物 ML 数据集与基准。 |
| [GuacaMol](https://pypi.org/project/guacamol/) | D | GPU ML | Benchmarks for de novo molecular design. | 从头分子设计的基准测试。 |
| [SchNetPack](https://pypi.org/project/schnetpack/) | D | GPU ML | Neural network potentials (SchNet, PaiNN) for atomistic systems. | 原子体系的神经网络势（SchNet、PaiNN）。 |
| [TorchANI](https://pypi.org/project/torchani/) | D | GPU ML | ANI neural network potentials in PyTorch. | PyTorch 实现的 ANI 神经网络势。 |
| [MACE](https://pypi.org/project/mace-torch/) | D | GPU ML | Equivariant message-passing interatomic potentials, incl. foundation models. | 等变消息传递原子间势，含通用基础模型。 |
| [CHGNet](https://pypi.org/project/chgnet/) | B | compiled · 已编译 | Pretrained universal neural network potential with charge information. | 含电荷信息的预训练通用神经网络势。 |
| [MatGL](https://pypi.org/project/matgl/) | D | GPU ML | Graph deep learning for materials (M3GNet, MEGNet). | 材料图深度学习（M3GNet、MEGNet）。 |
| [NequIP](https://pypi.org/project/nequip/) | D | GPU ML | E(3)-equivariant neural network interatomic potentials. | E(3) 等变神经网络原子间势。 |
| [FAIR Chem](https://pypi.org/project/fairchem-core/) | D | GPU ML | Meta FAIR's models for catalysis and materials (Open Catalyst, UMA). | Meta FAIR 的催化与材料模型（Open Catalyst、UMA）。 |
| [Orb models](https://pypi.org/project/orb-models/) | D | GPU ML | Orbital Materials' pretrained universal interatomic potentials. | Orbital Materials 的预训练通用原子间势。 |
| [e3nn](https://pypi.org/project/e3nn/) | D | GPU ML | Building blocks for E(3)-equivariant neural networks. | E(3) 等变神经网络的基础构件。 |
| [Polaris](https://pypi.org/project/polaris-lib/) | D | GPU ML | Benchmarking platform for ML in drug discovery. | 药物发现机器学习的基准平台。 |
| [metatensor](https://pypi.org/project/metatensor-core/) | X | ships Rust · 已含 Rust | Data format and core library for atomistic ML (Rust core). | 原子尺度机器学习的数据格式与核心库（Rust 内核）。 |
| [featomic](https://pypi.org/project/featomic/) | X | ships Rust · 已含 Rust | Fast atomistic representations (SOAP, LODE...) for ML (formerly rascaline). | 用于 ML 的快速原子表示（SOAP、LODE 等，原 rascaline）。 |

## Drug discovery, docking & biomolecules · 药物发现、对接与生物大分子

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [AutoDock Vina](https://pypi.org/project/vina/) | B | compiled · 已编译 | Python bindings for the AutoDock Vina docking engine. | AutoDock Vina 对接引擎的 Python 绑定。 |
| [Meeko](https://pypi.org/project/meeko/) | C | wrapper · 薄封装 | Prepares ligands/receptors for AutoDock (PDBQT). | 为 AutoDock 准备配体/受体（PDBQT）。 |
| [ODDT](https://pypi.org/project/oddt/) | C | wrapper · 薄封装 | Open Drug Discovery Toolkit: docking, scoring, fingerprints. | 开放药物发现工具包：对接、打分、指纹。 |
| [PLIP](https://pypi.org/project/plip/) | A | triage only · 仅完成评估 | Protein-ligand interaction profiler. | 蛋白-配体相互作用分析器。 |
| [PoseBusters](https://pypi.org/project/posebusters/) | A | triage only · 仅完成评估 | Plausibility checks for docked/generated ligand poses. | 检查对接或生成的配体构象是否合理。 |
| [DOCKSTRING](https://pypi.org/project/dockstring/) | C | wrapper · 薄封装 | Easy docking-score benchmarks for ML. | 便捷的对接分数基准，用于 ML。 |
| [Biopython](https://pypi.org/project/biopython/) | B | compiled · 已编译 | Tools for biological computation, incl. PDB structure parsing. | 生物计算工具，含 PDB 结构解析。 |
| [Biotite](https://pypi.org/project/biotite/) | X | ships Rust · 已含 Rust | Fast, NumPy-based structural biology and sequence toolkit. | 基于 NumPy 的快速结构生物学与序列工具包。 |
| [ProDy](https://pypi.org/project/prody/) | B | compiled · 已编译 | Protein structure dynamics analysis (ENM, PCA). | 蛋白质结构动力学分析（弹性网络、PCA）。 |
| [BioPandas](https://pypi.org/project/biopandas/) | A | triage only · 仅完成评估 | Loads PDB/MOL2 files into pandas DataFrames. | 把 PDB/MOL2 文件读成 pandas 数据框。 |
| [pdb-tools](https://pypi.org/project/pdb-tools/) | A | triage only · 仅完成评估 | Swiss-army knife for manipulating PDB files. | 处理 PDB 文件的瑞士军刀。 |
| [PROPKA](https://pypi.org/project/propka/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs_lgpl.propka`) | Predicts pKa values of ionizable groups in proteins. | 预测蛋白中可电离基团的 pKa。 |
| [PDB2PQR](https://pypi.org/project/pdb2pqr/) | A | triage only · 仅完成评估 | Prepares structures for electrostatics (protonation, charges). | 为静电计算准备结构（质子化、电荷）。 |
| [FreeSASA](https://pypi.org/project/freesasa/) | B | compiled · 已编译 | Solvent accessible surface area calculation. | 溶剂可及表面积计算。 |

## Spectroscopy, NMR & mass spectrometry · 光谱、核磁与质谱

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [nmrglue](https://pypi.org/project/nmrglue/) | A | triage only · 仅完成评估 | Reads, writes and processes NMR data (Bruker, Varian, NMRPipe...). | 读写与处理 NMR 数据（Bruker、Varian、NMRPipe 等）。 |
| [nmrsim](https://pypi.org/project/nmrsim/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.nmrsim`) | Simulates NMR spectra from chemical shifts and couplings. | 根据化学位移与耦合常数模拟 NMR 谱。 |
| [PyNMRSTAR](https://pypi.org/project/pynmrstar/) | X | ships Rust · 已含 Rust | Reads/writes NMR-STAR files (BMRB). | 读写 NMR-STAR 文件（BMRB）。 |
| [SpectroChemPy](https://pypi.org/project/spectrochempy/) | E | web/workflow/vis · 网络/工作流/可视化 | Processing and analysis of spectroscopic data (IR, Raman, NMR, UV-Vis). | 光谱数据处理与分析（IR、拉曼、NMR、紫外可见）。 |
| [chemotools](https://pypi.org/project/chemotools/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.chemotools`) | Spectral preprocessing for chemometrics, scikit-learn style. | 化学计量学光谱预处理，scikit-learn 风格。 |
| [RamPy](https://pypi.org/project/rampy/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs_gpl.rampy`) | Raman/IR spectra processing (baseline, peak fitting). | 拉曼/红外光谱处理（基线、峰拟合）。 |
| [brukeropus](https://pypi.org/project/brukeropus/) | A | triage only · 仅完成评估 | Reads Bruker OPUS FT-IR files. | 读取 Bruker OPUS 红外文件。 |
| [Larch](https://pypi.org/project/xraylarch/) | B | compiled · 已编译 | X-ray absorption (XAFS/XANES/EXAFS) analysis. | X 射线吸收谱（XAFS/XANES/EXAFS）分析。 |
| [HyperSpy](https://pypi.org/project/hyperspy/) | B | compiled · 已编译 | Multidimensional spectral data analysis (EELS, EDS). | 多维光谱数据分析（EELS、EDS）。 |
| [RADIS](https://pypi.org/project/radis/) | B | compiled · 已编译 | Fast line-by-line infrared spectra of gases. | 快速逐线计算气体红外光谱。 |
| [HITRAN API](https://pypi.org/project/hitran-api/) | E | web/workflow/vis · 网络/工作流/可视化 | Access and compute with the HITRAN spectroscopic database. | 访问并使用 HITRAN 光谱数据库。 |
| [pyOpenMS](https://pypi.org/project/pyopenms/) | B | compiled · 已编译 | Python bindings for OpenMS mass spectrometry. | OpenMS 质谱库的 Python 绑定。 |
| [Pyteomics](https://pypi.org/project/pyteomics/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.pyteomics`) | Proteomics/MS data: mass calculation, file parsing. | 蛋白质组学/质谱数据：质量计算、文件解析。 |
| [matchms](https://pypi.org/project/matchms/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.matchms`) | Import, clean and compare mass spectra. | 质谱导入、清洗与相似度比较。 |
| [spectrum_utils](https://pypi.org/project/spectrum_utils/) | A | triage only · 仅完成评估 | MS/MS spectrum processing and plotting. | MS/MS 谱图处理与绘图。 |
| [pymzML](https://pypi.org/project/pymzml/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.pymzml`, `chem_rs.numpress`) | Fast parsing of mzML mass-spec files. | 快速解析 mzML 质谱文件。 |
| [lmfit](https://pypi.org/project/lmfit/) | A | triage only · 仅完成评估 | Non-linear least-squares peak/curve fitting widely used for spectra. | 非线性最小二乘峰/曲线拟合，广泛用于光谱。 |
| [rustyms](https://pypi.org/project/rustyms/) | X | ships Rust · 已含 Rust | Proteomics mass spectrometry: peptide/fragment matching, written in Rust. | 蛋白质组质谱：肽段与碎片匹配，用 Rust 编写。 |

## Thermodynamics, kinetics & reaction engineering · 热力学、动力学与反应工程

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [Cantera](https://pypi.org/project/cantera/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Chemical kinetics, thermodynamics and transport for combustion and reactors. | 化学动力学、热力学与输运，用于燃烧和反应器。 |
| [thermo](https://pypi.org/project/thermo/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Thermodynamic properties and phase equilibria of chemicals and mixtures. | 化学品及混合物热力学性质与相平衡。 |
| [chemicals](https://pypi.org/project/chemicals/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Property data and correlations for thousands of chemicals. | 数千种化学品的物性数据与关联式。 |
| [fluids](https://pypi.org/project/fluids/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Fluid dynamics for chemical engineering (pipes, pumps, valves). | 化工流体力学（管道、泵、阀门）。 |
| [ht](https://pypi.org/project/ht/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Heat transfer correlations and exchanger design. | 传热关联式与换热器设计。 |
| [CoolProp](https://pypi.org/project/CoolProp/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | High-accuracy thermophysical properties of pure fluids and mixtures. | 纯流体与混合物的高精度热物性。 |
| [pycalphad](https://pypi.org/project/pycalphad/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | CALPHAD computational thermodynamics and phase diagrams. | CALPHAD 计算热力学与相图。 |
| [ThermoPack](https://pypi.org/project/thermopack/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Equations of state and phase equilibria (SINTEF/NTNU). | 状态方程与相平衡（SINTEF/NTNU）。 |
| [FeOs](https://pypi.org/project/feos/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Equations of state (PC-SAFT etc.) and DFT for fluids. | 流体状态方程（PC-SAFT 等）与经典密度泛函。 |
| [teqp](https://pypi.org/project/teqp/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Templated equation-of-state package with automatic differentiation. | 基于模板与自动微分的状态方程库。 |
| [ChemPy](https://pypi.org/project/chempy/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Chemistry toolkit: equilibria, kinetics ODEs, balancing reactions. | 化学工具包：化学平衡、动力学 ODE、配平方程式。 |
| [Reaktoro](https://anaconda.org/conda-forge/reaktoro) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Chemical equilibrium and kinetics for geochemistry (conda recommended). | 地球化学的化学平衡与动力学（建议 conda）。 |
| [phreeqpython](https://pypi.org/project/phreeqpython/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Python wrapper for PHREEQC aqueous geochemistry. | PHREEQC 水溶液地球化学的 Python 封装。 |
| [pyEQL](https://pypi.org/project/pyEQL/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Aqueous solution properties and chemistry. | 水溶液性质与化学计算。 |
| [Tellurium](https://pypi.org/project/tellurium/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Kinetic modeling (SBML) of reaction networks. | 反应网络（SBML）动力学建模。 |
| [num-dual](https://pypi.org/project/num-dual/) | T | [thermokin-rs](https://github.com/FelixJiashengFu/thermokin-rs) | Generalized dual numbers for exact derivatives (used by FeOs). | 广义对偶数，用于精确求导（FeOs 所用）。 |

## Electrochemistry & batteries · 电化学与电池

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [PyBaMM](https://pypi.org/project/pybamm/) | X | ships Rust · 已含 Rust | Fast, flexible battery modeling (DFN, SPM...). | 快速灵活的电池建模（DFN、SPM 等）。 |
| [impedance.py](https://pypi.org/project/impedance/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.impedance`) | Electrochemical impedance spectroscopy fitting. | 电化学阻抗谱拟合。 |
| [galvani](https://pypi.org/project/galvani/) | A | triage only · 仅完成评估 | Reads BioLogic and Arbin electrochemistry files. | 读取 BioLogic 与 Arbin 电化学数据文件。 |
| [cellpy](https://pypi.org/project/cellpy/) | A | triage only · 仅完成评估 | Battery cycling data processing. | 电池循环数据处理。 |
| [BEEP](https://pypi.org/project/beep/) | A | triage only · 仅完成评估 | Battery evaluation and early prediction (Toyota Research). | 电池评估与早期预测（丰田研究院）。 |

## Elements, formulas, units & general chemistry · 元素、化学式、单位与基础化学

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [periodictable](https://pypi.org/project/periodictable/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.periodictable`) | Periodic table with masses, isotopes, X-ray/neutron data. | 周期表：原子量、同位素、X 射线/中子数据。 |
| [mendeleev](https://pypi.org/project/mendeleev/) | A | Python fast path · Python 快速路径 (`chem_rs.mendeleev`) | Rich database of element and isotope properties. | 内容丰富的元素与同位素性质数据库。 |
| [molmass](https://pypi.org/project/molmass/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.molmass`) | Molecular mass, elemental composition and mass distribution. | 分子质量、元素组成与同位素质量分布。 |
| [chemlib](https://pypi.org/project/chemlib/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.chemlib`) | Educational chemistry: stoichiometry, balancing, electrochemistry. | 教学用化学库：化学计量、配平、电化学。 |
| [chemformula](https://pypi.org/project/chemformula/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.chemformula`) | Parses and formats chemical formulas (LaTeX, HTML). | 解析与格式化化学式（LaTeX、HTML）。 |
| [Pint](https://pypi.org/project/pint/) | A | Python fast path · Python 快速路径 (`chem_rs.pint`) | Physical units and conversions. | 物理单位与换算。 |
| [PyValem](https://pypi.org/project/pyvalem/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.pyvalem`) | Parses atomic/molecular states and formulas. | 解析原子/分子态与化学式。 |
| [SciPy constants](https://pypi.org/project/scipy/) | B | compiled · 已编译 | CODATA physical constants (scipy.constants) and numerics. | CODATA 物理常数（scipy.constants）及数值计算。 |
| [si-units](https://pypi.org/project/si-units/) | X | ships Rust · 已含 Rust | SI units and quantities for scalars and arrays (FeOs ecosystem). | 标量与数组的 SI 单位与物理量（FeOs 生态）。 |

## Visualization · 可视化

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [py3Dmol](https://pypi.org/project/py3Dmol/) | E | web/workflow/vis · 网络/工作流/可视化 | 3Dmol.js molecular viewer in Jupyter. | 在 Jupyter 中使用 3Dmol.js 查看分子。 |
| [NGLView](https://pypi.org/project/nglview/) | E | web/workflow/vis · 网络/工作流/可视化 | Interactive molecular/trajectory viewer for Jupyter. | Jupyter 中的交互式分子与轨迹查看器。 |
| [mols2grid](https://pypi.org/project/mols2grid/) | E | web/workflow/vis · 网络/工作流/可视化 | Interactive grid of molecules in notebooks. | 在 notebook 中以网格交互展示分子。 |
| [Chemiscope](https://pypi.org/project/chemiscope/) | E | web/workflow/vis · 网络/工作流/可视化 | Interactive exploration of structure-property maps. | 交互式探索结构-性质图谱。 |
| [PyMOL (open-source)](https://pypi.org/project/pymol-open-source/) | B | compiled · 已编译 | Classic molecular graphics system (conda recommended). | 经典分子图形系统（建议 conda 安装）。 |
| [OVITO](https://pypi.org/project/ovito/) | B | compiled · 已编译 | Visualization and analysis of particle simulations. | 粒子模拟的可视化与分析。 |
| [pymatviz](https://pypi.org/project/pymatviz/) | E | web/workflow/vis · 网络/工作流/可视化 | Plotting toolkit for materials informatics. | 材料信息学绘图工具。 |
| [Crystal Toolkit](https://pypi.org/project/crystal-toolkit/) | E | web/workflow/vis · 网络/工作流/可视化 | Web app framework for materials (Materials Project). | 材料 Web 应用框架（Materials Project）。 |
| [ipymolstar](https://pypi.org/project/ipymolstar/) | E | web/workflow/vis · 网络/工作流/可视化 | Mol* viewer as a Jupyter widget. | 作为 Jupyter 组件的 Mol* 查看器。 |

## File formats & I/O · 文件格式与读写

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [chemfiles](https://pypi.org/project/chemfiles/) | B | compiled · 已编译 | Reads/writes many trajectory and structure formats. | 读写多种轨迹与结构文件格式。 |
| [ccinput](https://pypi.org/project/ccinput/) | A | triage only · 仅完成评估 | Generates input files for computational chemistry packages. | 为计算化学程序生成输入文件。 |
| [xyz2graph](https://pypi.org/project/xyz2graph/) | A | Rust-backed API subset · 部分 API 使用 Rust (`chem_rs.xyz2graph`) | Converts XYZ files to molecular graphs and 3D plots. | 将 XYZ 文件转换为分子图与 3D 图像。 |

## Databases & web APIs · 数据库与网络接口

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [PubChemPy](https://pypi.org/project/pubchempy/) | E | web/workflow/vis · 网络/工作流/可视化 | Access to the PubChem database. | 访问 PubChem 数据库。 |
| [ChEMBL web client](https://pypi.org/project/chembl_webresource_client/) | E | web/workflow/vis · 网络/工作流/可视化 | Official client for ChEMBL web services. | ChEMBL 网络服务官方客户端。 |
| [chembl-downloader](https://pypi.org/project/chembl-downloader/) | E | web/workflow/vis · 网络/工作流/可视化 | Downloads and queries ChEMBL SQLite dumps. | 下载并查询 ChEMBL SQLite 数据。 |
| [CIRpy](https://pypi.org/project/cirpy/) | E | web/workflow/vis · 网络/工作流/可视化 | Client for NCI Chemical Identifier Resolver. | NCI 化学标识符解析服务客户端。 |
| [ChemSpiPy](https://pypi.org/project/chemspipy/) | E | web/workflow/vis · 网络/工作流/可视化 | Client for the ChemSpider API. | ChemSpider API 客户端。 |
| [NistChemPy](https://pypi.org/project/nistchempy/) | E | web/workflow/vis · 网络/工作流/可视化 | Search and fetch data from the NIST Chemistry WebBook. | 检索并获取 NIST 化学网络手册数据。 |
| [mp-api](https://pypi.org/project/mp-api/) | E | web/workflow/vis · 网络/工作流/可视化 | Official Materials Project API client. | Materials Project 官方 API 客户端。 |
| [OPTIMADE tools](https://pypi.org/project/optimade/) | E | web/workflow/vis · 网络/工作流/可视化 | OPTIMADE API tools for querying materials databases. | OPTIMADE 接口工具，用于查询材料数据库。 |
| [AFLOW](https://pypi.org/project/aflow/) | E | web/workflow/vis · 网络/工作流/可视化 | Python API for the AFLOW materials database. | AFLOW 材料数据库的 Python 接口。 |
| [PyPDB](https://pypi.org/project/pypdb/) | E | web/workflow/vis · 网络/工作流/可视化 | Search and fetch from the RCSB Protein Data Bank. | 检索与获取 RCSB 蛋白质数据库。 |
| [bioservices](https://pypi.org/project/bioservices/) | E | web/workflow/vis · 网络/工作流/可视化 | Access to many bio/chem web services (ChEBI, KEGG, UniProt...). | 访问多种生物/化学网络服务（ChEBI、KEGG、UniProt 等）。 |
| [QCPortal](https://pypi.org/project/qcportal/) | E | web/workflow/vis · 网络/工作流/可视化 | Client for QCArchive quantum chemistry datasets. | QCArchive 量子化学数据集客户端。 |

## Workflows & automation · 工作流与自动化

| Library 库 | Tier | Status 状态 | What it does | 功能 |
|---|---|---|---|---|
| [AiiDA](https://pypi.org/project/aiida-core/) | E | web/workflow/vis · 网络/工作流/可视化 | Workflow manager with full provenance for computational science. | 具备完整溯源的计算科学工作流管理器。 |
| [atomate2](https://pypi.org/project/atomate2/) | E | web/workflow/vis · 网络/工作流/可视化 | Materials science workflows (VASP, etc.) on jobflow. | 基于 jobflow 的材料计算工作流（VASP 等）。 |
| [jobflow](https://pypi.org/project/jobflow/) | E | web/workflow/vis · 网络/工作流/可视化 | Lightweight workflow library used by atomate2. | atomate2 使用的轻量工作流库。 |
| [FireWorks](https://pypi.org/project/FireWorks/) | E | web/workflow/vis · 网络/工作流/可视化 | Workflow and job management for high-throughput calculations. | 高通量计算的工作流与作业管理。 |
| [custodian](https://pypi.org/project/custodian/) | E | web/workflow/vis · 网络/工作流/可视化 | Error-correcting job wrapper for VASP, QChem, etc. | 带自动纠错的作业包装器（VASP、QChem 等）。 |
| [quacc](https://pypi.org/project/quacc/) | E | web/workflow/vis · 网络/工作流/可视化 | Platform-agnostic computational materials/chemistry recipes. | 与平台无关的计算材料/化学流程配方。 |
| [pyiron](https://pypi.org/project/pyiron/) | E | web/workflow/vis · 网络/工作流/可视化 | Integrated development environment for atomistic simulations. | 原子模拟的集成开发环境。 |
| [signac](https://pypi.org/project/signac/) | E | web/workflow/vis · 网络/工作流/可视化 | Data and workflow management for parameter-space studies. | 参数空间研究的数据与工作流管理。 |
