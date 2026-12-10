use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;
use pyo3::exceptions::{PyOverflowError, PyValueError};
use cr_numpress as np_;

fn err(e: np_::Error) -> PyErr {
    match e { np_::Error::Overflow => PyOverflowError::new_err("value does not fit the MS-Numpress encoding"),
              np_::Error::InvalidInput(m) => PyValueError::new_err(m),
              np_::Error::Corrupt(m) => PyValueError::new_err(format!("Corrupt input data: {m}")) }
}

macro_rules! dec {
    ($name:ident, $f:path) => {
        #[pyfunction]
        fn $name<'py>(py: Python<'py>, data: &[u8]) -> PyResult<Bound<'py, PyArray1<f64>>> {
            Ok($f(data).map_err(err)?.into_pyarray(py))
        }
    };
}
dec!(decode_linear, np_::decode_linear);
dec!(decode_pic, np_::decode_pic);
dec!(decode_slof, np_::decode_slof);

#[pyfunction]
fn encode_linear<'py>(py: Python<'py>, data: PyReadonlyArray1<f64>, fixed_point: f64) -> PyResult<Bound<'py, PyArray1<u8>>> {
    Ok(np_::encode_linear(data.as_slice()?, fixed_point).map_err(err)?.into_pyarray(py))
}
#[pyfunction]
fn encode_pic<'py>(py: Python<'py>, data: PyReadonlyArray1<f64>) -> PyResult<Bound<'py, PyArray1<u8>>> {
    Ok(np_::encode_pic(data.as_slice()?).map_err(err)?.into_pyarray(py))
}
#[pyfunction]
fn encode_slof<'py>(py: Python<'py>, data: PyReadonlyArray1<f64>, fixed_point: f64) -> PyResult<Bound<'py, PyArray1<u8>>> {
    Ok(np_::encode_slof(data.as_slice()?, fixed_point).map_err(err)?.into_pyarray(py))
}
#[pyfunction]
fn optimal_linear_fixed_point(data: PyReadonlyArray1<f64>) -> PyResult<f64> { Ok(np_::optimal_linear_fixed_point(data.as_slice()?)) }
#[pyfunction]
fn optimal_slof_fixed_point(data: PyReadonlyArray1<f64>) -> PyResult<f64> { Ok(np_::optimal_slof_fixed_point(data.as_slice()?)) }

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "numpress")?;
    m.add_function(wrap_pyfunction!(decode_linear, &m)?)?;
    m.add_function(wrap_pyfunction!(decode_pic, &m)?)?;
    m.add_function(wrap_pyfunction!(decode_slof, &m)?)?;
    m.add_function(wrap_pyfunction!(encode_linear, &m)?)?;
    m.add_function(wrap_pyfunction!(encode_pic, &m)?)?;
    m.add_function(wrap_pyfunction!(encode_slof, &m)?)?;
    m.add_function(wrap_pyfunction!(optimal_linear_fixed_point, &m)?)?;
    m.add_function(wrap_pyfunction!(optimal_slof_fixed_point, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
