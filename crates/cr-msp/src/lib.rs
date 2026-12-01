//! `cr-msp`: everything in the MSP-LLM pipeline (Noh et al., NeurIPS 2026,
//! arXiv 2602.07543) that runs on the CPU.
//!
//! The LLM itself (two LoRA adapters on Llama 3.1 8B Instruct) stays in
//! PyTorch. This crate covers what surrounds it, written from the paper and
//! the published prompt formats (the upstream code carries no licence, so
//! none of it is copied):
//!
//! * [`formula`]: a parser with the same grammar as pymatgen's
//!   `Composition` and a canonical key whose equality matches pymatgen's
//!   `reduced_formula` equality, which is how the paper scores precursors.
//! * [`group`]: the anion-part material-group rule used for the decision chain.
//! * [`ptype`]: the precursor-type rule that feeds the SOP prompt.
//! * [`prompt`]: PP and SOP prompts, byte-identical to the training and demo formats.
//! * [`parse`]: tolerant parsing of beam outputs into candidates.
//! * [`chem`]: element coverage and mass balance of a precursor set.
//! * [`metrics`]: Top-K exact match, NED, LCS-F1, multiset F1 and relaxed variants.
//! * [`split`]: target-disjoint and chemical-system splits plus a leakage audit.
pub mod chem;
pub mod formula;
pub mod group;
pub mod metrics;
pub mod parse;
pub mod prompt;
pub mod ptype;
pub mod split;
