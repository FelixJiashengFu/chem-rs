use numpy::{PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyArrayMethods};
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_impedance::{evaluate, Op};

/// prog: [(kind, a, slots)] with kind 0 = element a, 1 = series of a, 2 = parallel of a;
/// slots: [(is_param, value_or_index)]. Returns (real, imag) arrays (n_sets x n_freq).
#[pyfunction]
fn simulate<'py>(py: Python<'py>, prog: Vec<(u8, usize, Vec<(u8, f64)>)>, params: PyReadonlyArray2<f64>, f: PyReadonlyArray1<f64>)
                 -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
    let ops: Vec<Op> = prog.into_iter().map(|(k, a, slots)| match k {
        0 => Op::Elem(a as u8, slots.into_iter().map(|(isp, v)| if isp == 1 { Ok(v as usize) } else { Err(v) }).collect()),
        1 => Op::Series(a),
        _ => Op::Parallel(a),
    }).collect();
    let pa = params.as_array();
    let (n, k) = (pa.shape()[0], pa.shape()[1]);
    let rows: Vec<Vec<f64>> = (0..n).map(|i| pa.row(i).to_vec()).collect();
    let f = f.as_slice()?.to_vec();
    if ops.iter().any(|o| matches!(o, Op::Elem(_, s) if s.iter().any(|x| matches!(x, Ok(i) if *i >= k)))) {
        return Err(pyo3::exceptions::PyValueError::new_err("parameter index out of range"));
    }
    let res: Vec<Option<Vec<num_complex::Complex64>>> = py.detach(|| rows.par_iter().map(|p| evaluate(&ops, p, &f)).collect());
    let m = f.len();
    let re = PyArray2::<f64>::zeros(py, [n, m], false);
    let im = PyArray2::<f64>::zeros(py, [n, m], false);
    {
        let (mut r, mut i) = unsafe { (re.as_array_mut(), im.as_array_mut()) };
        for (a, v) in res.iter().enumerate() {
            let v = v.as_ref().ok_or_else(|| pyo3::exceptions::PyValueError::new_err("unsupported circuit"))?;
            for j in 0..m { r[[a, j]] = v[j].re; i[[a, j]] = v[j].im; }
        }
    }
    Ok((re, im))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "impedance")?;
    m.add_function(wrap_pyfunction!(simulate, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
