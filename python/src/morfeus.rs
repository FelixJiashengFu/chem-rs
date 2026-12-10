use numpy::{PyArray1, PyArray2, PyReadonlyArray2, PyReadonlyArray1, IntoPyArray};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use super::xyz_rows;

fn coordinates_and_radii(coords: &PyReadonlyArray2<f64>, radii: &PyReadonlyArray1<f64>) -> PyResult<(Vec<[f64; 3]>, Vec<f64>)> {
    let coords = xyz_rows(coords)?;
    let radii = radii.as_slice()?.to_vec();
    if coords.len() != radii.len() {
        return Err(PyValueError::new_err("expected one radius per coordinate"));
    }
    Ok((coords, radii))
}

#[pyfunction]
fn sasa_occluded<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, points: Vec<PyReadonlyArray2<'py, f64>>)
                      -> PyResult<Vec<Bound<'py, PyArray1<bool>>>> {
    let (c, r) = coordinates_and_radii(&coords, &radii)?;
    if points.len() != c.len() {
        return Err(PyValueError::new_err("expected one surface point array per coordinate"));
    }
    let p: Vec<_> = points.iter().map(xyz_rows).collect::<PyResult<_>>()?;
    let m = py.detach(|| cr_morfeus::sasa_occluded(&c, &r, &p));
    Ok(m.into_iter().map(|v| v.into_pyarray(py)).collect())
}

#[pyfunction]
fn buried_mask<'py>(py: Python<'py>, points: PyReadonlyArray2<f64>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, sphere_radius: f64)
                    -> PyResult<Bound<'py, PyArray1<bool>>> {
    let p = xyz_rows(&points)?;
    let (c, r) = coordinates_and_radii(&coords, &radii)?;
    Ok(py.detach(|| cr_morfeus::buried_mask(&p, &c, &r, sphere_radius)).into_pyarray(py))
}

/// Full SASA: per atom (points (n,3), occluded mask, n_accessible, summed directions).
#[pyfunction]
fn sasa_full<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, radii: PyReadonlyArray1<f64>, units: Vec<PyReadonlyArray2<'py, f64>>)
                  -> PyResult<Vec<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray1<bool>>, usize, (f64, f64, f64))>> {
    let (c, r) = coordinates_and_radii(&coords, &radii)?;
    if units.len() != c.len() {
        return Err(PyValueError::new_err("expected one unit-sphere point array per coordinate"));
    }
    let u: Vec<_> = units.iter().map(xyz_rows).collect::<PyResult<_>>()?;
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
    let (c, rr) = coordinates_and_radii(&coords, &radii)?;
    let (pts, mask) = py.detach(|| {
        let p = cr_morfeus::projection_grid(r, n, [center.0, center.1, center.2]);
        let m = cr_morfeus::buried_mask(&p, &c, &rr, r);
        (p, m)
    });
    let k = pts.len();
    let flat: Vec<f64> = pts.iter().flat_map(|p| p.iter().copied()).collect();
    Ok((PyArray2::from_owned_array(py, numpy::ndarray::Array2::from_shape_vec((k, 3), flat).unwrap()), mask.into_pyarray(py)))
}

#[pyfunction]
fn cone_search(py: Python<'_>, betas: PyReadonlyArray1<f64>, normals: PyReadonlyArray2<f64>, upper: f64, fma: bool, given: PyReadonlyArray2<f64>)
    -> PyResult<(u32, u8, Vec<usize>, f64, Vec<usize>, Vec<usize>, Vec<[usize; 3]>)> {
    let b = betas.as_array().to_vec();
    let nm = xyz_rows(&normals)?;
    let g = given.as_array();
    if nm.len() != b.len() || g.ncols() != 11 {
        return Err(PyValueError::new_err("expected one normal per beta angle and an (n, 11) cone table"));
    }
    let gv: Vec<([usize; 3], [(f64, [f64; 3]); 2])> = (0..g.shape()[0]).map(|i| {
        let r = g.row(i);
        ([r[0] as usize, r[1] as usize, r[2] as usize],
         [(r[3], [r[4], r[5], r[6]]), (r[7], [r[8], r[9], r[10]])])
    }).collect();
    let r = py.detach(|| cr_morfeus::cone::cone_search(&b, &nm, upper, fma, &gv));
    Ok((r.fragile, r.stage, r.tangent, r.angle, r.kept, r.max2, r.need))
}

#[pyfunction]
fn solid_mask<'py>(py: Python<'py>, points: PyReadonlyArray2<f64>, normals: PyReadonlyArray2<f64>, tans: Vec<f64>,
                   dists: PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let (p, m) = (xyz_rows(&points)?, xyz_rows(&normals)?);
    let d = dists.as_array();
    if d.shape() != [m.len(), p.len()] || tans.len() != m.len() {
        return Err(pyo3::exceptions::PyValueError::new_err("shape mismatch"));
    }
    let flat = d.as_slice().ok_or_else(|| pyo3::exceptions::PyValueError::new_err("dists must be C-contiguous"))?;
    let mask = py.detach(|| {
        let refs: Vec<&[f64]> = flat.chunks(p.len().max(1)).take(m.len()).collect();
        cr_morfeus::solid_mask(&p, &m, &tans, &refs)
    });
    Ok(mask.into_pyarray(py))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "morfeus")?;
    m.add_function(wrap_pyfunction!(sasa_occluded, &m)?)?;
    m.add_function(wrap_pyfunction!(buried_mask, &m)?)?;
    m.add_function(wrap_pyfunction!(sasa_full, &m)?)?;
    m.add_function(wrap_pyfunction!(buried_grid, &m)?)?;
    m.add_function(wrap_pyfunction!(cone_search, &m)?)?;
    m.add_function(wrap_pyfunction!(solid_mask, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
