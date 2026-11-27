use numpy::{IntoPyArray, PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::prelude::*;

fn rows3(a: &PyReadonlyArray2<f64>) -> Vec<[f64; 3]> {
    let v = a.as_array();
    (0..v.shape()[0]).map(|i| [v[[i, 0]], v[[i, 1]], v[[i, 2]]]).collect()
}

type NborOut<'py> = (Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<i64>>, Bound<'py, PyArray1<i64>>,
                     Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>,
                     Vec<(usize, Vec<f64>)>, Option<i64>);

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn nbor_list<'py>(py: Python<'py>, coords: PyReadonlyArray2<f64>, lat: PyReadonlyArray2<f64>, sym: Vec<usize>, nsym: usize,
                  comb: Vec<usize>, rcut: f64, max_n: usize, fma: bool) -> PyResult<NborOut<'py>> {
    let c = rows3(&coords);
    let l = rows3(&lat);
    let lat3 = [l[0], l[1], l[2]];
    let r = py.detach(|| cr_jarvis::nbor_list(&c, &lat3, &sym, nsym, &comb, rcut, max_n, fma));
    let shape = |v: Vec<f64>| -> PyResult<Bound<'py, PyArray2<f64>>> { Ok(v.into_pyarray(py).reshape([r.max_n, r.nat])?) };
    let [bx, by, bz] = r.bond;
    Ok((shape(r.dist)?, r.nn_id.into_pyarray(py).reshape([r.max_n, r.nat])?, r.nn.into_pyarray(py),
        shape(bx)?, shape(by)?, shape(bz)?, r.different_bond, r.warn))
}

#[allow(clippy::type_complexity)]
fn view<'a>(nat: usize, dist: &'a [f64], nn_id: &'a [i64], nn: &'a [i64], bx: &'a [f64], by: &'a [f64], bz: &'a [f64])
            -> cr_jarvis::NborView<'a> {
    cr_jarvis::NborView { nat, dist, nn_id, nn, bond: [bx, by, bz] }
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn ang_dist<'py>(py: Python<'py>, nat: usize, dist: PyReadonlyArray2<f64>, nn: PyReadonlyArray1<i64>, bondx: PyReadonlyArray2<f64>,
                 bondy: PyReadonlyArray2<f64>, bondz: PyReadonlyArray2<f64>)
                 -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let ids = vec![0i64; 0];
    let v = view(nat, dist.as_slice()?, &ids, nn.as_slice()?, bondx.as_slice()?, bondy.as_slice()?, bondz.as_slice()?);
    let (k, w) = py.detach(|| cr_jarvis::ang_dist(&v));
    Ok((k.into_pyarray(py), w.into_pyarray(py)))
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn ddf<'py>(py: Python<'py>, nat: usize, nn_id: PyReadonlyArray2<i64>, nn: PyReadonlyArray1<i64>, bondx: PyReadonlyArray2<f64>,
            bondy: PyReadonlyArray2<f64>, bondz: PyReadonlyArray2<f64>, fma: bool)
            -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let d = vec![0f64; 0];
    let v = view(nat, &d, nn_id.as_slice()?, nn.as_slice()?, bondx.as_slice()?, bondy.as_slice()?, bondz.as_slice()?);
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
