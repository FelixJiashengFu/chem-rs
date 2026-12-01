//! `chem_rs._core` — PyO3 extension exposing every `cr-*` crate as a submodule.
use pyo3::prelude::*;

mod selfies;
mod molmass;
mod periodictable;
mod chemformula;
mod pyvalem;
mod chemlib;
mod pysmiles;
mod matchms;
mod nmrsim;
mod pyteomics;
mod chemotools;
mod impedance;
mod numpress;
mod morfeus;
mod xyz2graph;
mod jarvis;
mod pymbar;
mod msp;

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    selfies::register(m)?;
    molmass::register(m)?;
    periodictable::register(m)?;
    chemformula::register(m)?;
    pyvalem::register(m)?;
    chemlib::register(m)?;
    pysmiles::register(m)?;
    matchms::register(m)?;
    nmrsim::register(m)?;
    pyteomics::register(m)?;
    chemotools::register(m)?;
    impedance::register(m)?;
    numpress::register(m)?;
    morfeus::register(m)?;
    xyz2graph::register(m)?;
    jarvis::register(m)?;
    pymbar::register(m)?;
    msp::register(m)?;
    Ok(())
}
