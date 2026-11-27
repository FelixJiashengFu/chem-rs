use pyo3::prelude::*;

/// (clean, resolved, [(symbol, count)]) or None when chemformula must decide.
#[pyfunction]
fn parse(formula: &str) -> Option<(String, String, Vec<(String, i64)>)> {
    cr_chemformula::parse(formula).map(|p| (p.clean, p.resolved, p.elements))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "chemformula")?;
    m.add_function(wrap_pyfunction!(parse, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
