use numpy::{PyArray1, PyArray2, PyReadonlyArray2, PyReadonlyArray1, PyArrayMethods, IntoPyArray};
use pyo3::prelude::*;

fn rows(a: &PyReadonlyArray2<f64>) -> Vec<[f64; 3]> {
    let v = a.as_array();
    (0..v.shape()[0]).map(|i| [v[[i, 0]], v[[i, 1]], v[[i, 2]]]).collect()
}

#[pyfunction]
fn sasa_occluded<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, points: Vec<PyReadonlyArray2<'py, f64>>)
                      -> PyResult<Vec<Bound<'py, PyArray1<bool>>>> {
    let c = rows(&coords);
    let r = radii.as_slice()?.to_vec();
    let p: Vec<Vec<[f64; 3]>> = points.iter().map(rows).collect();
    let m = py.detach(|| cr_morfeus::sasa_occluded(&c, &r, &p));
    Ok(m.into_iter().map(|v| v.into_pyarray(py)).collect())
}

#[pyfunction]
fn buried_mask<'py>(py: Python<'py>, points: PyReadonlyArray2<f64>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, sphere_radius: f64)
                    -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (p, c) = (rows(&points), rows(&coords));
    let r = radii.as_slice()?.to_vec();
    Ok(py.detach(|| cr_morfeus::buried_mask(&p, &c, &r, sphere_radius)).into_pyarray(py))
}

/// Full SASA: per atom (points (n,3), occluded mask, n_accessible, summed directions).
#[pyfunction]
fn sasa_full<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, units: Vec<PyReadonlyArray2<'py, f64>>)
                  -> PyResult<Vec<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<bool>>, usize, (f64, f64, f64))>> {
    let c = rows(&coords);
    let r = radii.as_slice()?.to_vec();
    let u: Vec<Vec<[f64; 3]>> = units.iter().map(rows).collect();
    let refs: Vec<&[[f64; 3]]> = u.iter().map(|v| v.as_slice()).collect();
    let res = py.detach(|| cr_morfeus::sasa_full(&c, &r, &refs));
    Ok(res.into_iter().map(|a| {
        let n = a.points.len();
        let flat: Vec<f64> = a.points.iter().flat_map(|p| p.iter().copied()).collect();
        let pts = numpy::ndarray::Array2::from_shape_vec((n, 3), flat).unwrap();
        (PyArray2::from_owned_array(py, pts), a.occluded.into_pyarray(py), a.n_accessible, (a.summed[0], a.summed[1], a.summed[2]))
    }).collect())
}

/// Filled projection sphere grid plus buried mask.
#[pyfunction]
fn buried_grid<'py>(py: Python<'py>, r: f64, n: usize, center: (f64, f64, f64), coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>)
                    -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<bool>>)> {
    let c = rows(&coords);
    let rr = radii.as_slice()?.to_vec();
    let (pts, mask) = py.detach(|| {
        let p = cr_morfeus::projection_grid(r, n, [center.0, center.1, center.2]);
        let m = cr_morfeus::buried_mask(&p, &c, &rr, r);
        (p, m)
    });
    let k = pts.len();
    let flat: Vec<f64> = pts.iter().flat_map(|p| p.iter().copied()).collect();
    Ok((PyArray2::from_owned_array(py, numpy::ndarray::Array2::from_shape_vec((k, 3), flat).unwrap()), mask.into_pyarray(py)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "morfeus")?;
    m.add_function(wrap_pyfunction!(sasa_occluded, &m)?)?;
    m.add_function(wrap_pyfunction!(buried_mask, &m)?)?;
    m.add_function(wrap_pyfunction!(sasa_full, &m)?)?;
    m.add_function(wrap_pyfunction!(buried_grid, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
