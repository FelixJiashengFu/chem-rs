use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// g, or None where upstream raises ParameterError (zero covariance).
#[pyfunction]
fn statistical_inefficiency(py: Python<'_>, a: PyReadonlyArray1<f64>, b: PyReadonlyArray1<f64>, fast: bool, mintime: f64)
                            -> PyResult<Option<(f64, bool)>> {
    let (a, b) = (a.as_slice()?.to_vec(), b.as_slice()?.to_vec());
    if a.len() != b.len() {
        return Err(PyValueError::new_err("time series must have the same length"));
    }
    Ok(py.detach(|| cr_pymbar::statistical_inefficiency(&a, &b, fast, mintime)).ok())
}

/// (g values, ok mask) for t = 0, nskip, ... < T - 1.
#[pyfunction]
fn equilibration_scan<'py>(py: Python<'py>, a: PyReadonlyArray1<f64>, fast: bool, nskip: usize)
                           -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<bool>>)> {
    let a = a.as_slice()?.to_vec();
    let r = py.detach(|| cr_pymbar::equilibration_scan(&a, fast, nskip));
    let ok: Vec<bool> = r.iter().map(|x| x.is_ok()).collect();
    let g: Vec<f64> = r.into_iter().map(|x| x.unwrap_or(0.0)).collect();
    Ok((g.into_pyarray(py), ok.into_pyarray(py)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pymbar")?;
    m.add_function(wrap_pyfunction!(statistical_inefficiency, &m)?)?;
    m.add_function(wrap_pyfunction!(equilibration_scan, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
