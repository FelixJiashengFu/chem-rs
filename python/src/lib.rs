//! `chem_rs._core` — PyO3 extension exposing every `cr-*` crate as a submodule.
use pyo3::prelude::*;

mod selfies;

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    selfies::register(m)?;
    Ok(())
}
