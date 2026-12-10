use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use super::xyz_rows;

type NborOut<'py> = (Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<i64>>, Bound<'py, PyArray1<i64>>,
                     Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>,
                     Vec<(usize, Vec<f64>)>, Option<i64>);

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn nbor_list<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, lat: PyReadonlyArray2<f64>, sym: Vec<usize>, nsym: usize,
                  comb: Vec<usize>, rcut: f64, max_n: usize, fma: bool) -> PyResult<NborOut<'py>> {
    let c = xyz_rows(&coords)?;
    let lat3: [[f64; 3]; 3] = xyz_rows(&lat)?.try_into().map_err(|_| PyValueError::new_err("expected a (3, 3) lattice"))?;
    if sym.len() != c.len() || sym.iter().any(|&s| s >= nsym) || nsym.checked_mul(nsym) != Some(comb.len()) {
        return Err(PyValueError::new_err("invalid atom symbols or bond-type table"));
    }
    if max_n.checked_mul(c.len()).filter(|&n| n <= isize::MAX as usize / size_of::<f64>()).is_none() {
        return Err(PyValueError::new_err("neighbor matrix dimensions are too large"));
    }
    let r = py.detach(|| cr_jarvis::nbor_list(&c, &lat3, &sym, nsym, &comb, rcut, max_n, fma));
    let shape = |v: Vec<f64>| -> PyResult<Bound<'py, PyArray2<f64>>> { Ok(v.into_pyarray(py).reshape([r.max_n, r.nat])?) };
    let [bx, by, bz] = r.bond;
    Ok((shape(r.dist)?, r.nn_id.into_pyarray(py).reshape([r.max_n, r.nat])?, r.nn.into_pyarray(py),
        shape(bx)?, shape(by)?, shape(bz)?, r.different_bond, r.warn))
}

#[allow(clippy::type_complexity)]
fn validate_neighbors(nat: usize, shape: &[usize], nn: &[i64], bonds: [&PyReadonlyArray2<f64>; 3]) -> PyResult<()> {
    let (slots, columns) = (shape[0], shape[1]);
    if columns != nat || bonds.iter().any(|bond| bond.as_array().shape() != shape) || nn.len() != nat
        || nn.iter().any(|&n| n < 0 || (n as u64) > slots as u64) {
        return Err(PyValueError::new_err("incompatible neighbor matrix dimensions or counts"));
    }
    Ok(())
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn ang_dist<'py>(py: Python<'py>, nat: usize, dist: PyReadonlyArray2<f64>, nn: PyReadonlyArray1<i64>, bondx: PyReadonlyArray2<f64>,
                 bondy: PyReadonlyArray2<f64>, bondz: PyReadonlyArray2<f64>)
                 -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let nn = nn.as_slice()?;
    validate_neighbors(nat, dist.as_array().shape(), nn, [&bondx, &bondy, &bondz])?;
    let v = cr_jarvis::NborView { nat, dist: dist.as_slice()?, nn_id: &[], nn,
                                 bond: [bondx.as_slice()?, bondy.as_slice()?, bondz.as_slice()?] };
    let (k, w) = py.detach(|| cr_jarvis::ang_dist(&v));
    Ok((k.into_pyarray(py), w.into_pyarray(py)))
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn ddf<'py>(py: Python<'py>, nat: usize, nn_id: PyReadonlyArray2<i64>, nn: PyReadonlyArray1<i64>, bondx: PyReadonlyArray2<f64>,
            bondy: PyReadonlyArray2<f64>, bondz: PyReadonlyArray2<f64>, fma: bool)
            -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let nn = nn.as_slice()?;
    let ids = nn_id.as_slice()?;
    validate_neighbors(nat, nn_id.as_array().shape(), nn, [&bondx, &bondy, &bondz])?;
    for (atom, &count) in nn.iter().enumerate() {
        if (0..count as usize).any(|slot| {
            let id = ids[slot * nat + atom];
            id < 0 || id as u64 >= nat as u64
        }) {
            return Err(PyValueError::new_err("neighbor index out of range"));
        }
    }
    let v = cr_jarvis::NborView { nat, dist: &[], nn_id: ids, nn,
                                 bond: [bondx.as_slice()?, bondy.as_slice()?, bondz.as_slice()?] };
    let (k, w) = py.detach(|| cr_jarvis::ddf(&v, fma));
    Ok((k.into_pyarray(py), w.into_pyarray(py)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "jarvis")?;
    m.add_function(wrap_pyfunction!(nbor_list, &m)?)?;
    m.add_function(wrap_pyfunction!(ang_dist, &m)?)?;
    m.add_function(wrap_pyfunction!(ddf, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
