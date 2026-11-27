use pyo3::prelude::*;
use pyo3::types::{PyList, PyTuple};
use pyo3::IntoPyObjectExt;

use cr_periodictable::{self as pt, Num, Tok};

fn num(py: Python<'_>, n: Num) -> PyResult<Py<PyAny>> {
    match n { Num::Int(i) => i.into_py_any(py), Num::Float(f) => f.into_py_any(py) }
}

fn toks<'py>(py: Python<'py>, t: &[Tok]) -> PyResult<Bound<'py, PyList>> {
    let l = PyList::empty(py);
    for x in t {
        match x {
            Tok::Atom { count, sym, iso, ion } => {
                l.append(PyTuple::new(py, [0u8.into_py_any(py)?, num(py, *count)?, sym.into_py_any(py)?, iso.into_py_any(py)?, ion.into_py_any(py)?])?)?;
            }
            Tok::Group { count, items } => {
                l.append(PyTuple::new(py, [1u8.into_py_any(py)?, num(py, *count)?, toks(py, items)?.into_any().unbind()])?)?;
            }
        }
    }
    Ok(l)
}

/// Parse with the compound grammar: None, or (tokens, density, lookups) where
/// tokens are (0, count, symbol, isotope, ion) / (1, count, [tokens]) and
/// density is None or (value, 'n'|'i').
#[pyfunction]
fn parse(py: Python<'_>, s: &str) -> PyResult<Option<(Py<PyAny>, Option<(Py<PyAny>, String)>, Vec<(String, u64, i64)>)>> {
    let Some(p) = pt::parse(s) else { return Ok(None) };
    let d = match p.density { Some((v, f)) => Some((num(py, v)?, (f as char).to_string())), None => None };
    Ok(Some((toks(py, &p.tokens)?.into_any().unbind(), d, p.lookups)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "periodictable")?;
    m.add_function(wrap_pyfunction!(parse, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
