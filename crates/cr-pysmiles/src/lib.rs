//! Rust port of pysmiles' aromaticity correction (`correct_aromatic_rings`),
//! including faithful replicas of the networkx algorithms it calls
//! (`max_weight_matching`, `biconnected_components`, `cycle_basis`,
//! bounded `simple_cycles`) and of the CPython set and networkx view
//! iteration orders that decide which Kekulé structure and which cycles
//! they produce.
pub mod pyset;
pub mod graph;
pub mod matching;
pub mod cycles;
pub mod aromatic;
