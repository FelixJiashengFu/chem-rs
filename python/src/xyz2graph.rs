use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Bonded pairs (i, j), i < j, row-major: returns (i array, j array).
#[pyfunction]
fn bonds<'py>(py: Python<'py>, xyz: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>)
              -> PyResult<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)> {
    let c = super::xyz_rows(&xyz)?;
    let r = radii.as_slice()?.to_vec();
    if r.len() != c.len() {
        return Err(PyValueError::new_err("expected one radius per coordinate"));
    }
    let p = py.detach(|| cr_xyz2graph::bonds(&c, &r));
    let (a, b): (Vec<i64>, Vec<i64>) = p.into_iter().map(|(i, j)| (i as i64, j as i64)).unzip();
    Ok((a.into_pyarray(py), b.into_pyarray(py)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "xyz2graph")?;
    m.add_function(wrap_pyfunction!(bonds, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
