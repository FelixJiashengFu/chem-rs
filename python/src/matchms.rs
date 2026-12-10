use numpy::{PyArray2, PyReadonlyArray1, PyArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_matchms::{score, Params, Peaks};

fn spectrum<'a>(mz: &'a PyReadonlyArray1<f64>, intensity: &'a PyReadonlyArray1<f64>) -> PyResult<Peaks<'a>> {
    let (mz, int) = (mz.as_slice()?, intensity.as_slice()?);
    if mz.len() != int.len() {
        return Err(PyValueError::new_err("m/z and intensity arrays must have the same length"));
    }
    Ok(Peaks { mz, int })
}

#[pyfunction]
#[pyo3(signature = (mz1, int1, mz2, int2, tolerance, mz_power, intensity_power, shifts))]
#[allow(clippy::too_many_arguments)]
fn pair(mz1: PyReadonlyArray1<f64>, int1: PyReadonlyArray1<f64>, mz2: PyReadonlyArray1<f64>, int2: PyReadonlyArray1<f64>,
        tolerance: f64, mz_power: f64, intensity_power: f64, shifts: Vec<f64>) -> PyResult<(f64, i64)> {
    let p = Params { tolerance, mz_power, intensity_power };
    let s1 = spectrum(&mz1, &int1)?;
    let s2 = spectrum(&mz2, &int2)?;
    Ok(score(&s1, &s2, &p, &shifts))
}

/// All-vs-all scores. `specs*` are lists of (mz, intensity) arrays,
/// `prec*` precursor m/z (only used when `modified`). Returns (score, matches)
/// matrices. `symmetric` computes the upper triangle and mirrors it.
#[pyfunction]
#[pyo3(signature = (specs1, specs2, prec1, prec2, tolerance, mz_power, intensity_power, modified, symmetric))]
#[allow(clippy::too_many_arguments)]
fn matrix<'py>(py: Python<'py>, specs1: Vec<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>,
               specs2: Vec<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>, prec1: Vec<f64>, prec2: Vec<f64>,
               tolerance: f64, mz_power: f64, intensity_power: f64, modified: bool, symmetric: bool)
               -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<i64>>)> {
    let own = |v: &Vec<(PyReadonlyArray1<'py, f64>, PyReadonlyArray1<'py, f64>)>| -> PyResult<Vec<(Vec<f64>, Vec<f64>)>> {
        v.iter().map(|(mz, intensity)| {
            let peaks = spectrum(mz, intensity)?;
            Ok((peaks.mz.to_vec(), peaks.int.to_vec()))
        }).collect()
    };
    let a = own(&specs1)?;
    let b = own(&specs2)?;
    let p = Params { tolerance, mz_power, intensity_power };
    let (n, m) = (a.len(), b.len());
    if symmetric && n != m {
        return Err(PyValueError::new_err("symmetric scoring requires the same number of spectra on each side"));
    }
    if modified && (prec1.len() != n || prec2.len() != m) {
        return Err(PyValueError::new_err("modified cosine requires one precursor m/z per spectrum"));
    }
    let rows: Vec<Vec<(f64, i64)>> = py.detach(|| (0..n).into_par_iter().map(|i| {
        let s1 = Peaks { mz: &a[i].0, int: &a[i].1 };
        (0..m).map(|j| {
            if symmetric && j < i { return (f64::NAN, -1); }
            let s2 = Peaks { mz: &b[j].0, int: &b[j].1 };
            if modified {
                let shift = prec1[i] - prec2[j];
                if shift.abs() <= tolerance { score(&s1, &s2, &p, &[0.0]) } else { score(&s1, &s2, &p, &[0.0, shift]) }
            } else { score(&s1, &s2, &p, &[0.0]) }
        }).collect()
    }).collect());
    let sc = PyArray2::<f64>::zeros(py, [n, m], false);
    let mt = PyArray2::<i64>::zeros(py, [n, m], false);
    {
        let mut s = unsafe { sc.as_array_mut() };
        let mut t = unsafe { mt.as_array_mut() };
        for i in 0..n { for j in 0..m {
            let (x, k) = if symmetric && j < i { rows[j][i] } else { rows[i][j] };
            s[[i, j]] = x; t[[i, j]] = k;
        } }
    }
    Ok((sc, mt))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "matchms")?;
    m.add_function(wrap_pyfunction!(pair, &m)?)?;
    m.add_function(wrap_pyfunction!(matrix, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
