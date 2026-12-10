use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

fn rows(a: &PyReadonlyArray2<f64>) -> PyResult<Vec<[f64; 3]>> {
    let v = a.as_array();
    if v.ncols() != 3 {
        return Err(PyValueError::new_err("expected three coordinate columns"));
    }
    Ok(v.rows().into_iter().map(|row| [row[0], row[1], row[2]]).collect())
}

/// EMT energies (before E0 is subtracted), forces and the unsymmetrised
/// stress sum. Returns None if the neighbour search cannot handle the cell.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn emt<'py>(py: Python<'py>, positions: PyReadonlyArray2<f64>, cell: PyReadonlyArray2<f64>, pbc: (bool, bool, bool),
            iz: Vec<usize>, par: PyReadonlyArray2<f64>, chi: PyReadonlyArray2<f64>, rc: f64, rc_list: f64, acut: f64)
            -> PyResult<Option<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)>> {
    let pos = rows(&positions)?;
    let c = rows(&cell)?;
    if c.len() != 3 || iz.len() != pos.len() { return Err(pyo3::exceptions::PyValueError::new_err("shape mismatch")); }
    let cellm = [c[0], c[1], c[2]];
    let pa = par.as_array();
    let col = |k: usize| pa.row(k).to_vec();
    let ns = pa.shape()[1];
    if pa.nrows() != 8 || chi.as_array().dim() != (ns, ns) {
        return Err(PyValueError::new_err("shape mismatch in EMT parameters"));
    }
    if iz.iter().any(|&z| z >= ns) { return Err(pyo3::exceptions::PyValueError::new_err("species index")); }
    let p = cr_ase_emt::Params {
        e0: col(0), s0: col(1), v0: col(2), eta2: col(3), kappa: col(4), lambda: col(5),
        inv12gamma1: col(6), neghalfv0overgamma2: col(7),
        chi: chi.as_array().iter().copied().collect(), rc, rc_list, acut,
    };
    let out = py.detach(|| {
        let nb = cr_ase_emt::neighbors(&pos, &cellm, [pbc.0, pbc.1, pbc.2], rc_list)?;
        Some(cr_ase_emt::emt(&iz, &nb, &p))
    });
    Ok(out.map(|o| {
        let n = o.forces.len();
        let f: Vec<f64> = o.forces.iter().flat_map(|x| x.iter().copied()).collect();
        let s: Vec<f64> = o.stress.iter().flat_map(|x| x.iter().copied()).collect();
        (o.energies.into_pyarray(py),
         numpy::ndarray::Array2::from_shape_vec((n, 3), f).unwrap().into_pyarray(py),
         numpy::ndarray::Array2::from_shape_vec((3, 3), s).unwrap().into_pyarray(py))
    }))
}

#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn desolvation(xyz: PyReadonlyArray2<f64>, res: Vec<i64>, chain: Vec<i64>, dvol: Vec<f64>, g: (f64, f64, f64),
               gres: i64, gchain: i64, desolv_cut2: f64, buried_cut2: f64, min4: f64) -> PyResult<(f64, i64)> {
    let x = rows(&xyz)?;
    if res.len() != x.len() || chain.len() != x.len() || dvol.len() != x.len() {
        return Err(pyo3::exceptions::PyValueError::new_err("shape mismatch"));
    }
    Ok(cr_propka::desolvation(&x, &res, &chain, &dvol, [g.0, g.1, g.2], gres, gchain, desolv_cut2, buried_cut2, min4))
}

#[pyfunction]
fn min_sq<'py>(py: Python<'py>, xyz: PyReadonlyArray2<f64>, start: Vec<usize>, t: PyReadonlyArray2<f64>)
    -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (x, tt) = (rows(&xyz)?, rows(&t)?);
    if start.is_empty() || start.windows(2).any(|w| w[0] > w[1]) || *start.last().unwrap() > x.len() {
        return Err(pyo3::exceptions::PyValueError::new_err("bad offsets"));
    }
    Ok(cr_propka::min_sq(&x, &start, &tt).into_pyarray(py))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let ase = PyModule::new(m.py(), "ase")?;
    ase.add_function(wrap_pyfunction!(emt, &ase)?)?;
    m.add_submodule(&ase)?;
    let pk = PyModule::new(m.py(), "propka")?;
    pk.add_function(wrap_pyfunction!(desolvation, &pk)?)?;
    pk.add_function(wrap_pyfunction!(min_sq, &pk)?)?;
    m.add_submodule(&pk)?;
    Ok(())
}
