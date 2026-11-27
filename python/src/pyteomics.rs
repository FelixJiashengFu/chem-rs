use numpy::{PyArray1, PyArray2, PyArrayMethods, IntoPyArray};
use pyo3::prelude::*;
use rayon::prelude::*;
use cr_pyteomics as k;

type Tab = Vec<Option<f64>>;

fn run<F>(py: Python<'_>, seqs: &[String], f: F) -> (Vec<f64>, Vec<usize>)
where F: Fn(&[u8]) -> Option<f64> + Sync {
    let r: Vec<Option<f64>> = py.detach(|| seqs.par_iter().map(|s| { let b = s.as_bytes(); if k::plain(b) { f(b) } else { None } }).collect());
    let bad = r.iter().enumerate().filter(|x| x.1.is_none()).map(|x| x.0).collect();
    (r.into_iter().map(|x| x.unwrap_or(f64::NAN)).collect(), bad)
}

/// Monoisotopic/average mass or m/z of plain sequences via Composition.
/// Returns (values, indices that need the upstream fallback).
#[pyfunction]
#[pyo3(signature = (seqs, labels, ion, terms, charge, carrier_mass, num, absolute))]
#[allow(clippy::too_many_arguments)]
fn calculate_mass_batch<'py>(py: Python<'py>, seqs: Vec<String>, labels: Vec<Option<Vec<(u32, i64)>>>, ion: Vec<(u32, i64)>,
                             terms: Vec<Option<k::Terms>>, charge: i64, carrier_mass: f64, num: i64, absolute: bool)
                             -> (Bound<'py, PyArray1<f64>>, Vec<usize>) {
    let (v, bad) = run(py, &seqs, |b| {
        let c = k::composition(b, &labels, &ion)?;
        Some(k::to_mz(k::comp_mass(&c, &terms)?, charge, carrier_mass, num, absolute))
    });
    (v.into_pyarray(py), bad)
}

/// Ordered compositions [(key, count), ...] (None = fallback).
#[pyfunction]
fn composition_batch(py: Python<'_>, seqs: Vec<String>, labels: Vec<Option<Vec<(u32, i64)>>>, ion: Vec<(u32, i64)>) -> Vec<Option<Vec<(u32, i64)>>> {
    py.detach(|| seqs.par_iter().map(|s| { let b = s.as_bytes(); if k::plain(b) { k::composition(b, &labels, &ion).map(|c| c.items) } else { None } }).collect())
}

fn finish(mut mass: f64, ion_add: Option<f64>, charge: i64, proton: f64, absolute: bool) -> f64 {
    if let Some(x) = ion_add { mass += x; }
    if charge != 0 {
        mass = (mass + proton * charge as f64) / charge as f64;
        if charge < 0 && absolute { mass = -mass; }
    }
    mass
}

#[pyfunction]
#[pyo3(signature = (seqs, aa, base, ion_add, charge, proton, absolute))]
#[allow(clippy::too_many_arguments)]
fn fast_mass_batch<'py>(py: Python<'py>, seqs: Vec<String>, aa: Tab, base: f64, ion_add: Option<f64>, charge: i64, proton: f64, absolute: bool)
                        -> (Bound<'py, PyArray1<f64>>, Vec<usize>) {
    let (v, bad) = run(py, &seqs, |b| Some(finish(k::residue_sum(b, &aa)? + base, ion_add, charge, proton, absolute)));
    (v.into_pyarray(py), bad)
}

#[pyfunction]
#[pyo3(signature = (seqs, aa, nterm, cterm, ion_add, charge, proton, absolute))]
#[allow(clippy::too_many_arguments)]
fn fast_mass2_batch<'py>(py: Python<'py>, seqs: Vec<String>, aa: Tab, nterm: f64, cterm: f64, ion_add: Option<f64>, charge: i64, proton: f64, absolute: bool)
                         -> (Bound<'py, PyArray1<f64>>, Vec<usize>) {
    let (v, bad) = run(py, &seqs, |b| Some(finish(k::fast_mass2(b, &aa, nterm, cterm)?, ion_add, charge, proton, absolute)));
    (v.into_pyarray(py), bad)
}

const MAX_EXP: f64 = 300.0;

#[pyfunction]
#[pyo3(signature = (seqs, pk, nterm_by, cterm_by, lo, hi, precision))]
#[allow(clippy::too_many_arguments)]
fn pi_batch<'py>(py: Python<'py>, seqs: Vec<String>, pk: Vec<k::Groups>, nterm_by: Vec<Option<k::Groups>>, cterm_by: Vec<Option<k::Groups>>,
                 lo: f64, hi: f64, precision: f64) -> (Bound<'py, PyArray1<f64>>, Vec<usize>) {
    let (v, bad) = run(py, &seqs, |b| {
        let c = k::label_counts(b, true);
        let g = k::groups_for(&c, b, &pk, &nterm_by, &cterm_by);
        if k::max_exponent(&g, lo, hi) > MAX_EXP { return None; }
        Some(k::pi(&c, &g, lo, hi, precision))
    });
    (v.into_pyarray(py), bad)
}

/// Charges at each pH: (n_seqs x n_pH matrix, fallback indices, rows where no group contributed).
#[pyfunction]
#[pyo3(signature = (seqs, pk, nterm_by, cterm_by, phs))]
fn charge_batch<'py>(py: Python<'py>, seqs: Vec<String>, pk: Vec<k::Groups>, nterm_by: Vec<Option<k::Groups>>, cterm_by: Vec<Option<k::Groups>>,
                     phs: Vec<f64>) -> (Bound<'py, PyArray2<f64>>, Vec<usize>, Vec<usize>) {
    let (lo, hi) = phs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
    let rows: Vec<Option<(Vec<f64>, bool)>> = py.detach(|| seqs.par_iter().map(|s| {
        let b = s.as_bytes();
        if !k::plain(b) { return None; }
        let c = k::label_counts(b, true);
        let g = k::groups_for(&c, b, &pk, &nterm_by, &cterm_by);
        if !phs.is_empty() && k::max_exponent(&g, lo, hi) > MAX_EXP { return None; }
        let mut any = false;
        let v = phs.iter().map(|&p| { let (x, a) = k::charge_at(&c, &g, p); any |= a; x }).collect();
        Some((v, any))
    }).collect());
    let (n, m) = (seqs.len(), phs.len());
    let out = PyArray2::<f64>::zeros(py, [n, m], false);
    let (mut bad, mut empty) = (vec![], vec![]);
    {
        let mut a = unsafe { out.as_array_mut() };
        for (i, r) in rows.iter().enumerate() {
            match r {
                None => { bad.push(i); for j in 0..m { a[[i, j]] = f64::NAN; } }
                Some((v, any)) => { if !any { empty.push(i); } for j in 0..m { a[[i, j]] = v[j]; } }
            }
        }
    }
    (out, bad, empty)
}

#[pyfunction]
fn rt_batch<'py>(py: Python<'py>, seqs: Vec<String>, rc: Tab) -> (Bound<'py, PyArray1<f64>>, Vec<usize>) {
    let (v, bad) = run(py, &seqs, |b| k::rt_sum(b, &rc));
    (v.into_pyarray(py), bad)
}

/// Neutral fragment ladders for plain sequences; None = fallback.
#[pyfunction]
fn fragments_batch<'py>(py: Python<'py>, seqs: Vec<String>, aa: Tab, start: f64, reverse: bool) -> Vec<Option<Bound<'py, PyArray1<f64>>>> {
    let r: Vec<Option<Vec<f64>>> = py.detach(|| seqs.par_iter().map(|s| {
        let b = s.as_bytes();
        if k::plain(b) { k::fragments(b, &aa, start, reverse) } else { None }
    }).collect());
    r.into_iter().map(|x| x.map(|v| v.into_pyarray(py))).collect()
}

/// Prepared pK tables (cached on the Python side).
#[pyclass(frozen)]
struct PkTables { pk: Vec<k::Groups>, nterm_by: Vec<Option<k::Groups>>, cterm_by: Vec<Option<k::Groups>> }

#[pymethods]
impl PkTables {
    #[new]
    fn new(pk: Vec<k::Groups>, nterm_by: Vec<Option<k::Groups>>, cterm_by: Vec<Option<k::Groups>>) -> Self { PkTables { pk, nterm_by, cterm_by } }

    /// pI of one plain sequence, None = fall back.
    fn pi(&self, seq: &str, lo: f64, hi: f64, precision: f64) -> Option<f64> {
        let b = seq.as_bytes();
        if !k::plain(b) { return None; }
        let c = k::label_counts(b, true);
        let g = k::groups_for(&c, b, &self.pk, &self.nterm_by, &self.cterm_by);
        if k::max_exponent(&g, lo, hi) > MAX_EXP { return None; }
        Some(k::pi(&c, &g, lo, hi, precision))
    }

    /// Charges at each pH and whether any group contributed; None = fall back.
    fn charge(&self, seq: &str, phs: Vec<f64>) -> Option<(Vec<f64>, bool)> {
        let b = seq.as_bytes();
        if !k::plain(b) { return None; }
        let c = k::label_counts(b, true);
        let g = k::groups_for(&c, b, &self.pk, &self.nterm_by, &self.cterm_by);
        let (lo, hi) = phs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &x| (a.0.min(x), a.1.max(x)));
        if !phs.is_empty() && k::max_exponent(&g, lo, hi) > MAX_EXP { return None; }
        let mut any = false;
        let v = phs.iter().map(|&p| { let (x, a) = k::charge_at(&c, &g, p); any |= a; x }).collect();
        Some((v, any))
    }
}

/// A prepared one-letter residue table (masses or retention coefficients).
#[pyclass(frozen)]
struct AaTable { t: Tab }

#[pymethods]
impl AaTable {
    #[new]
    fn new(t: Tab) -> Self { AaTable { t } }

    #[pyo3(signature = (seq, nterm, cterm, ion_add, charge, proton, absolute))]
    #[allow(clippy::too_many_arguments)]
    fn fast_mass2(&self, seq: &str, nterm: f64, cterm: f64, ion_add: Option<f64>, charge: i64, proton: f64, absolute: bool) -> Option<f64> {
        let b = seq.as_bytes();
        if !k::plain(b) { return None; }
        Some(finish(k::fast_mass2(b, &self.t, nterm, cterm)?, ion_add, charge, proton, absolute))
    }

    fn rt(&self, seq: &str) -> Option<f64> {
        let b = seq.as_bytes();
        if !k::plain(b) { return None; }
        k::rt_sum(b, &self.t)
    }

    /// Fragment m/z ladders, one array per charge in `charges`; None = fall back.
    fn fragments<'py>(&self, py: Python<'py>, seq: &str, start: f64, reverse: bool, charges: Vec<i64>, carrier: f64)
                      -> Option<Vec<Bound<'py, PyArray1<f64>>>> {
        let b = seq.as_bytes();
        if !k::plain(b) { return None; }
        let m = k::fragments(b, &self.t, start, reverse)?;
        Some(charges.iter().map(|&z| {
            let (zc, az) = ((z as f64) * carrier, (z.abs()) as f64);
            m.iter().map(|&x| (x + zc) / az).collect::<Vec<f64>>().into_pyarray(py)
        }).collect())
    }
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pyteomics")?;
    m.add_function(wrap_pyfunction!(calculate_mass_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(composition_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(fast_mass_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(fast_mass2_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(pi_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(charge_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(rt_batch, &m)?)?;
    m.add_function(wrap_pyfunction!(fragments_batch, &m)?)?;
    m.add_class::<PkTables>()?;
    m.add_class::<AaTable>()?;
    parent.add_submodule(&m)?;
    Ok(())
}
