use std::collections::HashMap;

use numpy::{IntoPyArray, ndarray::Array2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;

use cr_selfies::{self as sf, Constraints, Error};

/// Result of one translation: (status, text). status 0 = ok, 1 = SELFIES
/// error with message, 2 = rerun upstream to reproduce its behaviour.
type Out = (u8, Option<String>);

fn pack(r: Result<String, Error>) -> Out {
    match r {
        Ok(s) => (0, Some(s)),
        Err(Error::Selfies(m)) => (1, Some(m)),
        Err(Error::Fallback) => (2, None),
    }
}

#[pyfunction]
#[pyo3(signature = (smiles, strict=true))]
fn encoder(smiles: &str, strict: bool) -> Out {
    let c = sf::CONSTRAINTS.read().unwrap();
    pack(sf::encoder(smiles, strict, &c))
}

#[pyfunction]
fn decoder(selfies: &str) -> Out {
    let c = sf::CONSTRAINTS.read().unwrap();
    pack(sf::decoder(selfies, &c))
}

#[pyfunction]
#[pyo3(signature = (smiles, strict=true))]
fn encoder_batch(py: Python<'_>, smiles: Vec<String>, strict: bool) -> Vec<Out> {
    let c = sf::current_constraints();
    py.detach(|| smiles.par_iter().map(|s| pack(sf::encoder(s, strict, &c))).collect())
}

#[pyfunction]
fn decoder_batch(py: Python<'_>, selfies: Vec<String>) -> Vec<Out> {
    let c = sf::current_constraints();
    py.detach(|| selfies.par_iter().map(|s| pack(sf::decoder(s, &c))).collect())
}

#[pyfunction]
fn set_constraints(c: HashMap<String, i32>) -> PyResult<()> {
    let c = Constraints::new(c);
    c.validate().map_err(PyValueError::new_err)?;
    *sf::CONSTRAINTS.write().unwrap() = c;
    Ok(())
}

#[pyfunction]
fn get_constraints() -> HashMap<String, i32> { sf::current_constraints().map }

#[pyfunction]
fn preset_constraints(name: &str) -> PyResult<HashMap<String, i32>> {
    Constraints::preset(name).map(|c| c.map).ok_or_else(|| PyValueError::new_err(format!("unrecognized preset name '{name}'")))
}

#[pyfunction]
fn len_selfies(s: &str) -> usize { sf::len_selfies(s) }

#[pyfunction]
fn split_selfies(s: &str) -> PyResult<Vec<String>> {
    sf::split(s).map_err(|_| PyValueError::new_err("malformed SELFIES string, hanging '[' bracket"))
}

/// Label-encode a batch into an (n, pad_to_len) int64 array (enhancement:
/// upstream only offers per-string Python lists). Symbols missing from the
/// vocabulary raise KeyError in the wrapper; here they come back as -1.
#[pyfunction]
fn batch_labels<'py>(py: Python<'py>, selfies: Vec<String>, vocab: HashMap<String, i64>, pad_to_len: i64, nop: i64)
    -> PyResult<(Bound<'py, numpy::PyArray2<i64>>, Vec<usize>)> {
    let rows: Vec<Result<Vec<i64>, ()>> = py.detach(|| selfies.par_iter().map(|s| {
        let toks = sf::split(s).map_err(|_| ())?;
        Ok(toks.iter().map(|t| vocab.get(t.as_str()).copied().unwrap_or(-1)).collect())
    }).collect());
    let mut bad = Vec::new();
    let width = rows.iter().filter_map(|r| r.as_ref().ok()).map(|r| r.len()).max().unwrap_or(0).max(pad_to_len.max(0) as usize);
    let mut a = Array2::<i64>::from_elem((selfies.len(), width), nop);
    for (i, r) in rows.into_iter().enumerate() {
        match r {
            Ok(v) => for (j, x) in v.into_iter().enumerate() { a[(i, j)] = x; },
            Err(()) => bad.push(i),
        }
    }
    Ok((a.into_pyarray(py), bad))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "selfies")?;
    m.add_function(wrap_pyfunction!(encoder, &m)?)?;
    m.add_function(wrap_pyfunction!(decoder, &m)?)?;
    m.add_function(wrap_pyfunction!(encoder_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(decoder_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(set_constraints, &m)?)?;
    m.add_function(wrap_pyfunction!(get_constraints, &m)?)?;
    m.add_function(wrap_pyfunction!(preset_constraints, &m)?)?;
    m.add_function(wrap_pyfunction!(len_selfies, &m)?)?;
    m.add_function(wrap_pyfunction!(split_selfies, &m)?)?;
    m.add_function(wrap_pyfunction!(batch_labels, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
