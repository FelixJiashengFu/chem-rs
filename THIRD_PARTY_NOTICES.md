# Third-party notices

chem-rs contains Rust ports of code from the projects below. Each crate's `license` field states the licence of
the code it ports; the original copyright notices are reproduced here.

| Crate | Ported from | Copyright | Licence |
|---|---|---|---|
| `cr-selfies` | SELFIES 2.2.0 | Mario Krenn, Alston Lo, Robert Pollice and contributors | Apache-2.0 |
| `cr-molmass` | molmass 2026.11.1 | © Christoph Gohlke | BSD-3-Clause |
| `cr-periodictable` | periodictable 2.1.0 | Paul Kienzle and contributors | public domain |
| `cr-chemformula` | chemformula 1.5.1 | © 2021 Axel Müller | MIT |
| `cr-pyvalem` | PyValem 3.1.0 | © 2012–2026 Christian Hill and Martin Haničinec | Apache-2.0 |
| `cr-chemlib` | chemlib 2.2.4 | Hari Ambethkar and contributors | MIT |
| `cr-pysmiles` | pysmiles 2.1.1 | P. C. Kroon and contributors | Apache-2.0 |
| `cr-pysmiles` | networkx 3.x (`max_weight_matching`, `biconnected_components`, `cycle_basis`, `simple_cycles`) | NetworkX Developers (Aric Hagberg and contributors) | BSD-3-Clause |
| `cr-pyvalem`, `cr-periodictable` | grammar semantics of pyparsing 3.x | © Paul McGuire | MIT |
| `cr-selfies`, `cr-pysmiles` | CPython `set` table behaviour (Objects/setobject.c) | © Python Software Foundation | PSF-2.0 |
| `cr-matchms` | matchms 1.0.0 (`CosineGreedy`, `ModifiedCosineGreedy`) | matchms developer team | Apache-2.0 |
| `cr-nmrsim` | nmrsim 0.7.1 (spin Hamiltonian, transition intensities) | © 2026 Geoffrey M. Sametz | MIT |
| `cr-pyteomics` | Pyteomics 5.0.2 (mass, electrochem, achrom) | Lev Levitsky, Anton Goloborodko, Joshua Klein and contributors | Apache-2.0 |
| `cr-chemotools` | chemotools 0.5.0 (AsLS, AirPLS, ArPLS, Whittaker) | © 2026 Pau Cabaneros (with Niklas Zell) | MIT |
| `cr-impedance` | impedance.py 1.7.1 (circuit elements) | © 2021 impedance.py developers | MIT |
| `cr-numpress` | MS-Numpress format (reference `MSNumpress.cpp`) | © 2013 Johan Teleman | Apache-2.0 |
| `cr-morfeus` | MORFEUS 0.8.0 (`SASA`, `BuriedVolume` point kernels; `ConeAngle` internal search; `SolidAngle` shadow test) | © Kjell Jorner and contributors | MIT |
| `cr-xyz2graph` | xyz2graph 3.5.1 (bond criterion) | © Mykola Zotko | ISC |
| `cr-jarvis` | JARVIS-Tools 2026.6.12 (`NeighborsAnalysis`) | Kamal Choudhary and contributors (NIST) | MIT |
| `chem_rs.matminer`, `chem_rs.pymatgen` (Python) | matminer 0.10.1 (RDF, PRDF); pymatgen 2026.10 (`get_unique_families`) | © The Regents of the University of California (LBNL); Pymatgen Development Team | BSD-3-Clause; MIT |
| `cr-pymbar` | pymbar 4.0.3 (`timeseries`) | Levi N. Naden, Jaime Rodriguez-Guerra, Michael R. Shirts, John D. Chodera and contributors | MIT |
| `chem_rs.prolif` (Python) | ProLIF 2.2.3 (`VdWContact`) | Cédric Bouysset and contributors | Apache-2.0 |
| `cr-msp` | formula grammar and `reduced_formula` equality of pymatgen 2026.10 `Composition` (re-implemented, no code copied) | Pymatgen Development Team | MIT |
| `copyleft/crates/cr-ase-emt` (package `chem-rs-lgpl`) | ASE 3.29 (`ase/calculators/emt.py`) | © ASE developers | LGPL-2.1-or-later |
| `copyleft/crates/cr-propka`, `chem_rs_lgpl.propka` (package `chem-rs-lgpl`) | PROPKA 3.5.1 (`energy.py`, `determinants.py`) | © Jensen group and PROPKA contributors | LGPL-2.1 |
| `copyleft/gpl/crates/cr-rampy`, `chem_rs_gpl.rampy` (package `chem-rs-gpl`) | RamPy 0.6.4 (`baseline.py`, `filters.py`) | © Charles Le Losq and contributors | GPL-2.0 |
| `cr-numpy`, `cr-chemotools`, `cr-pyteomics`, `cr-pymbar` | NumPy pairwise summation, CPython `sum()` compensation | © NumPy Developers; © Python Software Foundation | BSD-3-Clause; PSF-2.0 |

**MSP-LLM (`cr-msp`, `chem_rs.msp`).** The implementation follows the paper by Noh et al. and the
released data formats. The upstream code is excluded. [arXiv:2602.07543](https://arxiv.org/abs/2602.07543)
For the optional model backend, the prompt texts are reproduced only so that the published adapters receive the input they
were trained on; the material-group rule follows the paper's description (after ElemwiseRetro, Kim et al.);
the metrics follow the paper's definitions. The adapters
(`HeewoongNoh/Llama-3.1-8B-MSP-LLM-adapters`) are not distributed with chem-rs; `chem_rs.msp.Planner` downloads them
at run time together with the base model `meta-llama/Meta-Llama-3.1-8B-Instruct`. Both are Llama Materials under the
Llama 3.1 Community License Agreement (© Meta Platforms, Inc.) and its Acceptable Use Policy, which users accept on
the Hugging Face Hub. Built with Llama. The MSP-LLM data derive from the text-mined solid-state synthesis dataset of
Kononova et al., Scientific Data 6, 203 (2019), released under CC BY 4.0; chem-rs ships none of it.

The project licence texts are [Apache-2.0](LICENSE-APACHE) and [MIT](LICENSE-MIT).
The following upstream licence texts accompany the main distribution.

- [CPython](licenses/CPython.txt)
- [matminer](licenses/matminer.txt)
- [molmass](licenses/molmass.txt)
- [NetworkX](licenses/NetworkX.txt)
- [NumPy](licenses/NumPy.txt)
- [xyz2graph](licenses/xyz2graph.txt)

The separate copyleft distributions include their own licence texts, [LGPL-2.1](copyleft/LICENSE)
and [GPL-2.0](copyleft/gpl/LICENSE).
