use std::collections::HashMap;
use std::sync::RwLock;
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_pyvalem::{Tables, Formula};

static TABLES: RwLock<Option<Tables>> = RwLock::new(None);

type Out = (String, String, String, String, i64, Option<i64>, Option<f64>, Vec<(String, Option<i64>, bool)>);

fn out(f: Formula) -> Out {
    (f.formula, f.html, f.latex, f.slug, f.charge, f.natoms, f.rmm, f.stoich)
}

/// Load the atom/isotope mass tables (from `pyvalem.atom_data`).
#[pyfunction]
fn set_tables(atoms: HashMap<String, Option<f64>>, isotopes: HashMap<String, Option<f64>>) {
    *TABLES.write().unwrap() = Some(Tables { atoms, isotopes });
}

/// (formula, html, latex, slug, charge, natoms, rmm, [(key, stoich, is_isotope)])
/// or None when PyValem must handle the string.
#[pyfunction]
fn parse(formula: &str) -> Option<Out> {
    let g = TABLES.read().unwrap();
    cr_pyvalem::parse(formula, g.as_ref()?).map(out)
}

#[pyfunction]
fn parse_batch(py: Python<'_>, formulas: Vec<String>) -> Vec<Option<Out>> {
    let g = TABLES.read().unwrap();
    let Some(t) = g.as_ref() else { return vec![None; formulas.len()] };
    py.detach(|| formulas.par_iter().map(|s| cr_pyvalem::parse(s, t).map(out)).collect())
}

/// Masses (NaN where undefined or where PyValem must decide) for many formulas.
#[pyfunction]
fn batch_mass<'py>(py: Python<'py>, formulas: Vec<String>) -> (Vec<f64>, Vec<bool>) {
    let g = TABLES.read().unwrap();
    let Some(t) = g.as_ref() else { return (vec![f64::NAN; formulas.len()], vec![false; formulas.len()]) };
    py.detach(|| formulas.par_iter().map(|s| match cr_pyvalem::parse(s, t) {
        Some(f) => (f.rmm.unwrap_or(f64::NAN), true),
        None => (f64::NAN, false),
    }).unzip())
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pyvalem")?;
    m.add_function(wrap_pyfunction!(set_tables, &m)?)?;
    m.add_function(wrap_pyfunction!(parse, &m)?)?;
    m.add_function(wrap_pyfunction!(parse_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(batch_mass, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
