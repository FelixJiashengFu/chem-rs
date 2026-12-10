use cr_msp::{chem, formula, group, metrics, parse, prompt, ptype, split};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;

fn comp(f: &str) -> PyResult<formula::Composition> {
    formula::Composition::parse(f).map_err(|e| PyValueError::new_err(format!("{f:?}: {e}")))
}

/// Scoring key of a formula (pymatgen `reduced_formula` equality).
#[pyfunction]
fn reduced_key(f: &str) -> String { formula::reduced_key(f) }

#[pyfunction]
fn reduced_keys(py: Python<'_>, fs: Vec<String>) -> Vec<String> {
    py.detach(|| fs.par_iter().map(|f| formula::reduced_key(f)).collect())
}

/// [(symbol, amount), ...] in pymatgen order; raises ValueError if invalid.
#[pyfunction]
fn composition(f: &str) -> PyResult<Vec<(&'static str, f64)>> {
    Ok(comp(f)?.items.iter().map(|&(z, a)| (formula::symbol(z), a)).collect())
}

#[pyfunction]
fn is_valid_formula(f: &str) -> bool { formula::Composition::parse(f).is_ok() }

#[pyfunction]
fn chemical_system(f: &str) -> PyResult<String> { Ok(comp(f)?.chemical_system()) }

#[pyfunction]
fn material_group(f: &str) -> Option<&'static str> { group::material_group(f) }

#[pyfunction]
fn material_groups(py: Python<'_>, fs: Vec<String>) -> Vec<Option<&'static str>> {
    py.detach(|| fs.par_iter().map(|f| group::material_group(f)).collect())
}

#[pyfunction]
fn precursor_type(p: &str) -> &'static str { ptype::precursor_type(p) }

#[pyfunction]
fn types_present(ps: Vec<String>) -> Vec<&'static str> { ptype::types_present(&ps) }

#[pyfunction]
fn py_list(items: Vec<String>) -> String { prompt::py_list(&items) }

#[pyfunction]
fn pp_prompt(f: &str) -> String { prompt::pp_prompt(f) }

#[pyfunction]
#[pyo3(signature = (formula, precursors, context=None))]
fn sop_prompt(formula: &str, precursors: Vec<String>, context: Option<&str>) -> String {
    prompt::sop_prompt(formula, &precursors, context)
}

#[pyfunction]
fn context_text(host: &str, dopant: &str, material_class: &str, prop: &str, composition_control: &str) -> String {
    prompt::context_text(host, dopant, material_class, prop, composition_control)
}

fn cand_dict<'py>(py: Python<'py>, c: parse::Candidate, repaired: bool) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("material_group", c.group)?;
    d.set_item("precursor_types", c.precursor_types)?;
    d.set_item("precursors", c.precursors)?;
    d.set_item("operations", c.operations)?;
    d.set_item("repaired", repaired)?;
    d.set_item("issues", c.issues)?;
    Ok(d)
}

/// Parse one generated text into a candidate dict (None if no list literal).
#[pyfunction]
fn parse_output<'py>(py: Python<'py>, text: &str, sop: bool) -> PyResult<Option<Bound<'py, PyDict>>> {
    match parse::parse_output(text) {
        None => Ok(None),
        Some(p) => {
            let c = parse::validate(&p.items, sop);
            cand_dict(py, c, p.repaired).map(Some)
        }
    }
}

/// Parse a beam of generated texts in parallel.
#[pyfunction]
fn parse_outputs<'py>(py: Python<'py>, texts: Vec<String>, sop: bool) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let parsed: Vec<Option<(parse::Candidate, bool)>> = py.detach(|| {
        texts.par_iter().map(|t| parse::parse_output(t).map(|p| (parse::validate(&p.items, sop), p.repaired))).collect()
    });
    parsed.into_iter().map(|o| o.map(|(c, r)| cand_dict(py, c, r)).transpose()).collect()
}

#[pyfunction]
fn parse_slot(s: &str) -> Vec<String> { parse::parse_slot(s) }

#[pyfunction]
fn normalize_operation(op: &str) -> String { parse::normalize_operation(op) }

/// (missing, foreign) source-element symbols of a precursor set.
#[pyfunction]
fn coverage(target: &str, precursors: Vec<String>) -> PyResult<(Vec<&'static str>, Vec<&'static str>)> {
    let t = comp(target)?;
    let ps = precursors.iter().map(|p| comp(p)).collect::<PyResult<Vec<_>>>()?;
    let c = chem::coverage(&t, &ps);
    let s = |v: Vec<usize>| v.into_iter().map(formula::symbol).collect();
    Ok((s(c.missing), s(c.foreign)))
}

/// Precursor amounts per formula unit that balance all source elements, or None.
#[pyfunction]
fn mass_balance(target: &str, precursors: Vec<String>) -> PyResult<Option<Vec<f64>>> {
    let t = comp(target)?;
    let ps = precursors.iter().map(|p| comp(p)).collect::<PyResult<Vec<_>>>()?;
    Ok(chem::mass_balance(&t, &ps))
}

/// For each (target, precursor set): (parses, covers, balances).
#[pyfunction]
fn check_precursor_sets(py: Python<'_>, targets: Vec<String>, sets: Vec<Vec<String>>) -> Vec<(bool, bool, bool)> {
    py.detach(|| {
        targets
            .par_iter()
            .zip(sets.par_iter())
            .map(|(t, s)| {
                let Ok(t) = formula::Composition::parse(t) else { return (false, false, false) };
                let Ok(ps) = s.iter().map(|p| formula::Composition::parse(p)).collect::<Result<Vec<_>, _>>() else {
                    return (false, false, false);
                };
                (true, chem::coverage(&t, &ps).missing.is_empty(), chem::mass_balance(&t, &ps).is_some())
            })
            .collect()
    })
}

#[pyfunction]
fn ned_similarity(pred: Vec<String>, gt: Vec<String>) -> f64 { metrics::ned_similarity(&pred, &gt) }
#[pyfunction]
fn lcs_f1(pred: Vec<String>, gt: Vec<String>) -> f64 { metrics::lcs_f1(&pred, &gt) }
#[pyfunction]
fn multiset_f1(pred: Vec<String>, gt: Vec<String>) -> f64 { metrics::multiset_f1(&pred, &gt) }
#[pyfunction]
fn set_f1(pred: Vec<String>, gt: Vec<String>) -> f64 { metrics::set_f1(&pred, &gt) }
#[pyfunction]
fn element_f1(target: &str, precursors: Vec<String>) -> f64 { metrics::element_f1(target, &precursors) }

fn topk_dict<'py>(py: Python<'py>, r: &metrics::TopK) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    let n = r.n.max(1) as f64;
    for (i, k) in r.ks.iter().enumerate() {
        let e = PyDict::new(py);
        e.set_item("exact", r.rate(i))?;
        e.set_item("ned", r.ned[i] / n)?;
        e.set_item("lcs", r.lcs[i] / n)?;
        e.set_item("msf1", r.msf1[i] / n)?;
        d.set_item(format!("top{k}"), e)?;
    }
    d.set_item("n", r.n)?;
    Ok(d)
}

type Items = Vec<Vec<Vec<String>>>;

fn check_alignment(expected: usize, lengths: &[(&str, usize)]) -> PyResult<()> {
    for &(name, actual) in lengths {
        if actual != expected {
            return Err(PyValueError::new_err(format!(
                "{name} must contain one entry per reference record (expected {expected}, got {actual})"
            )));
        }
    }
    Ok(())
}

#[pyfunction]
fn eval_pp<'py>(py: Python<'py>, gt: Vec<Vec<String>>, preds: Items, ks: Vec<usize>) -> PyResult<Bound<'py, PyDict>> {
    check_alignment(gt.len(), &[("pp_beams", preds.len())])?;
    let r = py.detach(|| metrics::eval_pp(&gt, &preds, &ks));
    topk_dict(py, &r)
}

#[pyfunction]
fn eval_sop<'py>(py: Python<'py>, gt_ops: Vec<Vec<String>>, preds: Items, ks: Vec<usize>) -> PyResult<Bound<'py, PyDict>> {
    check_alignment(gt_ops.len(), &[("sop_beams", preds.len())])?;
    let r = py.detach(|| metrics::eval_sop(&gt_ops, &preds, &ks));
    topk_dict(py, &r)
}

#[pyfunction]
fn eval_msp<'py>(py: Python<'py>, gt_prec: Vec<Vec<String>>, gt_ops: Vec<Vec<String>>, pp_top1: Vec<Vec<String>>, preds: Items,
                 ks: Vec<usize>) -> PyResult<Bound<'py, PyDict>> {
    check_alignment(gt_prec.len(), &[
        ("gt_operations", gt_ops.len()), ("pp_top1", pp_top1.len()), ("msp_beams", preds.len()),
    ])?;
    let r = py.detach(|| metrics::eval_msp(&gt_prec, &gt_ops, &pp_top1, &preds, &ks));
    topk_dict(py, &r)
}

/// Relaxed MSP (Appendix E.5). `pp` is ("exact"|"set_f1"|"elem_f1", threshold),
/// `op` is ("exact"|"ned"|"lcs"|"f1", threshold). Returns (rates per K, PP pass share).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn eval_msp_relaxed(py: Python<'_>, targets: Vec<String>, gt_prec: Vec<Vec<String>>, gt_ops: Vec<Vec<String>>,
                    pp_top1: Vec<Vec<String>>, preds: Items, ks: Vec<usize>, pp: (String, f64), op: (String, f64))
                    -> PyResult<(Vec<f64>, f64)> {
    check_alignment(gt_prec.len(), &[
        ("targets", targets.len()), ("gt_operations", gt_ops.len()), ("pp_top1", pp_top1.len()),
        ("msp_beams", preds.len()),
    ])?;
    let ppc = match pp.0.as_str() {
        "exact" => metrics::PpCriterion::Exact,
        "set_f1" => metrics::PpCriterion::SetF1(pp.1),
        "elem_f1" => metrics::PpCriterion::ElemF1(pp.1),
        o => return Err(PyValueError::new_err(format!("unknown PP criterion {o:?}"))),
    };
    let opc = match op.0.as_str() {
        "exact" => metrics::OpCriterion::Exact,
        "ned" => metrics::OpCriterion::Ned(op.1),
        "lcs" => metrics::OpCriterion::Lcs(op.1),
        "f1" => metrics::OpCriterion::F1(op.1),
        o => return Err(PyValueError::new_err(format!("unknown operation criterion {o:?}"))),
    };
    Ok(py.detach(|| metrics::eval_msp_relaxed(&targets, &gt_prec, &gt_ops, &pp_top1, &preds, &ks, ppc, opc)))
}

fn grouping(g: &str) -> PyResult<split::Grouping> {
    Ok(match g {
        "formula" => split::Grouping::Formula,
        "reduced" => split::Grouping::Reduced,
        "chemical_system" => split::Grouping::ChemicalSystem,
        o => return Err(PyValueError::new_err(format!("unknown grouping {o:?}"))),
    })
}

#[pyfunction]
fn group_keys(py: Python<'_>, formulas: Vec<String>, by: &str) -> PyResult<Vec<String>> {
    let g = grouping(by)?;
    Ok(py.detach(|| formulas.par_iter().map(|f| split::group_key(f, g)).collect()))
}

/// 0 = train, 1 = valid, 2 = test for each record; no group spans two parts.
#[pyfunction]
fn group_split(groups: Vec<String>, frac_valid: f64, frac_test: f64, seed: u64) -> Vec<u8> {
    split::group_split(&groups, frac_valid, frac_test, seed)
}

/// Per test formula: (same text, same reduced formula, same chemical system,
/// nearest L1 distance, index of nearest training formula or -1).
#[pyfunction]
fn audit(py: Python<'_>, train: Vec<String>, test: Vec<String>) -> Vec<(bool, bool, bool, f64, i64)> {
    py.detach(|| {
        split::audit(&train, &test)
            .into_iter()
            .map(|r| {
                let idx = if r.nearest_index == usize::MAX { -1 } else { r.nearest_index as i64 };
                (r.same_text, r.same_reduced, r.same_system, r.nearest_l1, idx)
            })
            .collect()
    })
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "msp")?;
    m.add("SYSTEM_PROMPT", prompt::SYSTEM_PROMPT)?;
    m.add("OPERATIONS", prompt::OPERATIONS.to_vec())?;
    m.add("GROUPS", group::GROUPS.to_vec())?;
    m.add("TYPE_ORDER", ptype::TYPE_ORDER.to_vec())?;
    macro_rules! add { ($($f:ident),*) => { $( m.add_function(wrap_pyfunction!($f, &m)?)?; )* } }
    add!(reduced_key, reduced_keys, composition, is_valid_formula, chemical_system, material_group, material_groups,
         precursor_type, types_present, py_list, pp_prompt, sop_prompt, context_text, parse_output, parse_outputs,
         parse_slot, normalize_operation, coverage, mass_balance, check_precursor_sets, ned_similarity, lcs_f1,
         multiset_f1, set_f1, element_f1, eval_pp, eval_sop, eval_msp, eval_msp_relaxed, group_keys, group_split, audit);
    parent.add_submodule(&m)?;
    Ok(())
}
