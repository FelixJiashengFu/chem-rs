use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;

#[pyfunction]
#[pyo3(signature = (v, j, cutoff=0.001))]
fn peaklist(py: Python<'_>, v: Vec<f64>, j: Vec<Vec<f64>>, cutoff: f64) -> PyResult<Vec<(f64, f64)>> {
    py.detach(|| cr_nmrsim::peaklist(&v, &j, cutoff)).map_err(PyValueError::new_err)
}

/// Many spin systems at once (e.g. a parameter scan), in parallel.
#[pyfunction]
#[pyo3(signature = (systems, cutoff=0.001))]
fn peaklist_batch(py: Python<'_>, systems: Vec<(Vec<f64>, Vec<Vec<f64>>)>, cutoff: f64) -> PyResult<Vec<Vec<(f64, f64)>>> {
    py.detach(|| systems.par_iter().map(|(v, j)| cr_nmrsim::peaklist(v, j, cutoff)).collect::<Result<_, _>>())
        .map_err(PyValueError::new_err)
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "nmrsim")?;
    m.add_function(wrap_pyfunction!(peaklist, &m)?)?;
    m.add_function(wrap_pyfunction!(peaklist_batch, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
