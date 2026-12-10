//! `chem_rs._core` — PyO3 extension exposing every `cr-*` crate as a submodule.
use numpy::PyReadonlyArray2;
use pyo3::exceptions::PyValueError;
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

fn xyz_rows(input: &PyReadonlyArray2<f64>) -> PyResult<Vec<[f64; 3]>> {
    let array = input.as_array();
    if array.ncols() != 3 {
        return Err(PyValueError::new_err("expected an array with shape (n, 3)"));
    }
    Ok(array.rows().into_iter().map(|row| [row[0], row[1], row[2]]).collect())
}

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
