use pyo3::prelude::*;
use rayon::prelude::*;

/// Ordered [(symbol, count)] like chemlib.parse.parse_formula, or None.
#[pyfunction]
fn parse_formula(formula: &str) -> Option<Vec<(String, u64)>> {
    cr_chemlib::parse_formula(formula)
}

/// Molar masses summed atom by atom in chemlib's order; NaN where chemlib
/// must decide (unknown symbol, non-ASCII, empty formula).
#[pyfunction]
fn batch_molar_mass(py: Python<'_>, formulas: Vec<String>, symbols: Vec<String>, masses: Vec<f64>) -> Vec<f64> {
    py.detach(|| formulas.par_iter().map(|f| {
        let Some(c) = cr_chemlib::parse_formula(f) else { return f64::NAN };
        if c.is_empty() { return f64::NAN; }
        let mut m = 0.0f64;
        let mut first = true;
        for (s, n) in &c {
            let Some(i) = symbols.iter().position(|x| x == s) else { return f64::NAN };
            for _ in 0..*n {
                // `mass = 0; mass += x` : int 0 + float is exact, then float adds
                m = if first { masses[i] } else { m + masses[i] };
                first = false;
            }
        }
        m
    }).collect())
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "chemlib")?;
    m.add_function(wrap_pyfunction!(parse_formula, &m)?)?;
    m.add_function(wrap_pyfunction!(batch_molar_mass, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
