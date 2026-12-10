use numpy::{PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_impedance::{evaluate, Op, NPARAMS};

/// prog: [(kind, a, slots)] with kind 0 = element a, 1 = series of a, 2 = parallel of a;
/// slots: [(is_param, value_or_index)]. Returns (real, imag) arrays (n_sets x n_freq).
#[pyfunction]
fn simulate<'py>(py: Python<'py>, prog: Vec<(u8, usize, Vec<(u8, f64)>)>, params: PyReadonlyArray2<f64>, f: PyReadonlyArray1<f64>)
                 -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
    let pa = params.as_array();
    let (n, k) = (pa.shape()[0], pa.shape()[1]);
    let mut depth = 0;
    let mut ops = Vec::with_capacity(prog.len());
    for (kind, arg, slots) in prog {
        let op = match kind {
            0 if Some(&slots.len()) == NPARAMS.get(arg) => {
                let slots = slots.into_iter().map(|(kind, value)| match kind {
                    0 => Ok(Err(value)),
                    1 if value >= 0.0 && value < k as f64 && value.fract() == 0.0 => Ok(Ok(value as usize)),
                    _ => Err(PyValueError::new_err("invalid parameter slot")),
                }).collect::<PyResult<_>>()?;
                depth += 1;
                Op::Elem(arg as u8, slots)
            }
            1 | 2 if slots.is_empty() && (1..=depth).contains(&arg) => {
                depth = depth - arg + 1;
                if kind == 1 { Op::Series(arg) } else { Op::Parallel(arg) }
            }
            _ => return Err(PyValueError::new_err("unsupported circuit operation")),
        };
        ops.push(op);
    }
    if depth != 1 {
        return Err(PyValueError::new_err("incomplete circuit program"));
    }
    let rows: Vec<Vec<f64>> = (0..n).map(|i| pa.row(i).to_vec()).collect();
    let f = f.as_slice()?.to_vec();
    let res: Vec<Option<Vec<num_complex::Complex64>>> = py.detach(|| rows.par_iter().map(|p| evaluate(&ops, p, &f)).collect());
    let m = f.len();
    let re = PyArray2::<f64>::zeros(py, [n, m], false);
    let im = PyArray2::<f64>::zeros(py, [n, m], false);
    {
        let (mut r, mut i) = unsafe { (re.as_array_mut(), im.as_array_mut()) };
        for (a, v) in res.iter().enumerate() {
            let v = v.as_ref().ok_or_else(|| PyValueError::new_err("unsupported circuit"))?;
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
