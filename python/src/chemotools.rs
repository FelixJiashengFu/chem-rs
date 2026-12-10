use numpy::{PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyArrayMethods, IntoPyArray, PyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_chemotools::{baseline, Band, Method, Solver};

fn method(name: &str, param: f64) -> PyResult<Method> {
    Ok(match name {
        "asls" => Method::AsLs { penalty: param },
        "airpls" => Method::AirPls,
        "arpls" => Method::ArPls { ratio: param },
        _ => return Err(pyo3::exceptions::PyValueError::new_err("unknown method")),
    })
}

fn solver(dtd: &PyReadonlyArray2<f64>, lam: f64, n: usize, n_weights: usize) -> PyResult<Solver> {
    let a = dtd.as_array();
    if a.shape() != [3, n] || n_weights != n {
        return Err(PyValueError::new_err("expected a (3, n) band matrix and n weights for n samples"));
    }
    let rows: Vec<Vec<f64>> = (0..3).map(|r| (0..n).map(|j| a[[r, j]]).collect()).collect();
    Ok(Solver::new(&Band { sup2: &rows[0], sup1: &rows[1], main: &rows[2] }, lam))
}

/// One baseline run on a single spectrum: (z, w) or None (fall back).
#[pyfunction]
#[pyo3(signature = (x, w, dtd, lam, max_iter, name, param))]
#[allow(clippy::too_many_arguments)]
fn calculate_baseline<'py>(py: Python<'py>, x: PyReadonlyArray1<f64>, w: PyReadonlyArray1<f64>, dtd: PyReadonlyArray2<f64>,
                           lam: f64, max_iter: usize, name: &str, param: f64)
                           -> PyResult<Option<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)>> {
    let (x, w) = (x.as_slice()?.to_vec(), w.as_slice()?.to_vec());
    let s = solver(&dtd, lam, x.len(), w.len())?;
    let m = method(name, param)?;
    let r = py.detach(|| baseline(&s, &x, &w, max_iter, m));
    Ok(r.map(|(z, w)| (z.into_pyarray(py), w.into_pyarray(py))))
}

/// Baseline-corrected rows `X - z` (parallel); rows that need the fallback are
/// listed in the second return value and left untouched.
#[pyfunction]
#[pyo3(signature = (x, w, dtd, lam, max_iter, name, param))]
#[allow(clippy::too_many_arguments)]
fn correct<'py>(py: Python<'py>, x: PyReadonlyArray2<f64>, w: PyReadonlyArray1<f64>, dtd: PyReadonlyArray2<f64>,
                lam: f64, max_iter: usize, name: &str, param: f64) -> PyResult<(Bound<'py, PyArray2<f64>>, Vec<usize>)> {
    let a = x.as_array();
    let (r, c) = (a.shape()[0], a.shape()[1]);
    let rows: Vec<Vec<f64>> = (0..r).map(|i| a.row(i).to_vec()).collect();
    let w = w.as_slice()?.to_vec();
    let s = solver(&dtd, lam, c, w.len())?;
    let m = method(name, param)?;
    let res: Vec<Option<Vec<f64>>> = py.detach(|| rows.par_iter().map(|x| {
        baseline(&s, x, &w, max_iter, m).map(|(z, _)| x.iter().zip(&z).map(|(a, b)| a - b).collect())
    }).collect());
    let out = PyArray2::<f64>::zeros(py, [r, c], false);
    let mut bad = vec![];
    {
        let mut o = unsafe { out.as_array_mut() };
        for (i, v) in res.iter().enumerate() {
            let row = match v {
                Some(corrected) => corrected,
                None => { bad.push(i); &rows[i] }
            };
            for (j, &value) in row.iter().enumerate() { o[[i, j]] = value; }
        }
    }
    Ok((out, bad))
}

/// Whittaker smoothing of each row with fixed weights (parallel).
#[pyfunction]
fn smooth<'py>(py: Python<'py>, x: PyReadonlyArray2<f64>, w: PyReadonlyArray1<f64>, dtd: PyReadonlyArray2<f64>, lam: f64)
               -> PyResult<(Bound<'py, PyArray2<f64>>, Vec<usize>)> {
    let a = x.as_array();
    let (r, c) = (a.shape()[0], a.shape()[1]);
    let rows: Vec<Vec<f64>> = (0..r).map(|i| a.row(i).to_vec()).collect();
    let w = w.as_slice()?.to_vec();
    let s = solver(&dtd, lam, c, w.len())?;
    let res: Vec<Option<Vec<f64>>> = py.detach(|| rows.par_iter().map(|x| s.solve(x, &w)).collect());
    let out = PyArray2::<f64>::zeros(py, [r, c], false);
    let mut bad = vec![];
    {
        let mut o = unsafe { out.as_array_mut() };
        for (i, v) in res.iter().enumerate() {
            match v { Some(v) => for j in 0..c { o[[i, j]] = v[j]; }, None => bad.push(i) }
        }
    }
    Ok((out, bad))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "chemotools")?;
    m.add_function(wrap_pyfunction!(calculate_baseline, &m)?)?;
    m.add_function(wrap_pyfunction!(correct, &m)?)?;
    m.add_function(wrap_pyfunction!(smooth, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
