use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;

/// Whittaker system solve; None when the banded solve is not safe.
#[pyfunction]
fn whittaker<'py>(py: Python<'py>, w: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>, lam: f64)
    -> PyResult<Option<Bound<'py, PyArray1<f64>>>> {
    let (w, y) = (w.as_array().to_vec(), y.as_array().to_vec());
    if w.len() != y.len() { return Err(pyo3::exceptions::PyValueError::new_err("shape mismatch")); }
    let z = py.detach(|| cr_rampy::whittaker(&w, &y, lam, &cr_rampy::diff_gram(y.len(), 2)));
    Ok(z.map(|z| z.into_pyarray(py)))
}

#[pyfunction]
fn drpls<'py>(py: Python<'py>, w: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>, lam: f64, eta: f64)
    -> PyResult<Option<Bound<'py, PyArray1<f64>>>> {
    let (w, y) = (w.as_array().to_vec(), y.as_array().to_vec());
    if w.len() != y.len() { return Err(pyo3::exceptions::PyValueError::new_err("shape mismatch")); }
    let n = y.len();
    let z = py.detach(|| cr_rampy::drpls(&w, &y, lam, eta, &cr_rampy::diff_gram(n, 1), &cr_rampy::diff_gram(n, 2)));
    Ok(z.map(|z| z.into_pyarray(py)))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let r = PyModule::new(m.py(), "rampy")?;
    r.add_function(wrap_pyfunction!(whittaker, &r)?)?;
    r.add_function(wrap_pyfunction!(drpls, &r)?)?;
    m.add_submodule(&r)?;
    Ok(())
}
