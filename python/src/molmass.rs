use numpy::{IntoPyArray, PyArray1};
use pyo3::prelude::*;
use rayon::prelude::*;

use cr_molmass as mm;

/// Parsed formula. `elements` is None when the element parser must be left
/// to molmass (it then raises the appropriate FormulaError).
#[pyclass(frozen, module = "chem_rs._core.molmass")]
pub struct RsFormula {
    #[pyo3(get)]
    expanded: String,
    #[pyo3(get)]
    nocharge: String,
    #[pyo3(get)]
    charge: i64,
    el: Option<mm::Elements>,
}

#[pymethods]
impl RsFormula {
    #[getter]
    fn ok(&self) -> bool { self.el.is_some() }
    /// `_elements` as a list of (symbol, [(massnumber, count), ...]) in molmass dict order.
    fn elements(&self) -> Option<Vec<(&'static str, Vec<(u32, i64)>)>> {
        self.el.as_ref().map(|el| el.iter().map(|(e, v)| (mm::ELEMENTS[*e].0, v.clone())).collect())
    }
    fn mass(&self) -> Option<f64> { self.el.as_ref().map(|e| mm::mass(e, self.charge)) }
    fn isotope(&self) -> Option<(f64, f64, i64)> { self.el.as_ref().map(|e| mm::isotope(e, self.charge)) }
    fn hill(&self, divisor: i64) -> Option<String> { self.el.as_ref().map(|e| mm::hill_formula(e, divisor, self.charge)) }
    fn gcd(&self) -> Option<i64> { self.el.as_ref().map(|e| mm::gcd(e, self.charge)) }
    fn atoms(&self) -> Option<i64> { self.el.as_ref().map(mm::atoms) }
    fn composition(&self, isotopic: bool) -> Option<Vec<(String, i64, f64, f64)>> {
        self.el.as_ref().map(|e| mm::composition(e, self.charge, isotopic))
    }
    #[pyo3(signature = (min_fraction, min_intensity=None))]
    fn spectrum(&self, py: Python<'_>, min_fraction: f64, min_intensity: Option<f64>) -> Option<Vec<(i64, f64, f64)>> {
        let el = self.el.as_ref()?;
        Some(py.detach(|| mm::spectrum(el, self.charge, min_fraction, min_intensity)))
    }
}

fn opts<'a>(groups: &'a Option<Vec<(String, String)>>, pg: bool, po: bool, pf: bool, pa: bool) -> mm::Options<'a> {
    mm::Options { groups: groups.as_deref(), parse_groups: pg, parse_oligos: po, parse_fractions: pf, parse_arithmetic: pa }
}

/// `Formula.__init__` work; None when molmass must handle the input itself.
#[pyfunction]
#[pyo3(signature = (formula, groups, parse_groups, parse_oligos, parse_fractions, parse_arithmetic, allow_empty))]
#[allow(clippy::too_many_arguments)]
fn parse(formula: &str, groups: Option<Vec<(String, String)>>, parse_groups: bool, parse_oligos: bool,
         parse_fractions: bool, parse_arithmetic: bool, allow_empty: bool) -> Option<RsFormula> {
    let o = opts(&groups, parse_groups, parse_oligos, parse_fractions, parse_arithmetic);
    let expanded = mm::from_string(formula, &o).ok()?;
    let (nocharge, charge) = mm::split_charge(&expanded).ok()?;
    if nocharge.is_empty() && (charge != 0 || !allow_empty) { return None; }
    let el = mm::parse_elements(&nocharge).ok();
    Some(RsFormula { expanded, nocharge, charge, el })
}

#[pyfunction]
fn split_charge(f: &str) -> Option<(String, i64)> { mm::split_charge(f).ok() }

#[pyfunction]
fn format_charge(charge: i64, prefix: &str) -> String { mm::format_charge(charge, prefix) }

/// Average masses of many formulas (NaN where molmass must be consulted).
#[pyfunction]
fn batch_mass<'py>(py: Python<'py>, formulas: Vec<String>, monoisotopic: bool) -> Bound<'py, PyArray1<f64>> {
    let o = mm::Options::default();
    let v: Vec<f64> = py.detach(|| formulas.par_iter().map(|f| {
        match mm::parse(f, &o, true) {
            Ok(p) if !p.elements.is_empty() || p.charge == 0 => {
                if monoisotopic { mm::isotope(&p.elements, p.charge).0 } else { mm::mass(&p.elements, p.charge) }
            }
            _ => f64::NAN,
        }
    }).collect());
    v.into_pyarray(py)
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "molmass")?;
    m.add_class::<RsFormula>()?;
    m.add_function(wrap_pyfunction!(parse, &m)?)?;
    m.add_function(wrap_pyfunction!(split_charge, &m)?)?;
    m.add_function(wrap_pyfunction!(format_charge, &m)?)?;
    m.add_function(wrap_pyfunction!(batch_mass, &m)?)?;
    m.add("MOLMASS_VERSION", mm::MOLMASS_VERSION)?;
    parent.add_submodule(&m)?;
    Ok(())
}
