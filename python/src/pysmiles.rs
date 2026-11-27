use pyo3::prelude::*;
use cr_pysmiles::aromatic::{correct_aromatic_rings as car, Atom, Input, Wr};

type Res = Option<(Vec<bool>, Vec<u8>, bool)>;

/// Aromaticity correction on a molecule given as flat arrays (see
/// chem_rs/pysmiles.py). Returns (aromatic flags, edge write codes
/// [0 keep, 1 -> 1, 2 -> 2, 3 -> 1.5], kekulization warning) or None.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn correct_aromatic_rings(py: Python<'_>, keys: Vec<u64>, aromatic: Vec<bool>, star: Vec<bool>, arom_el: Vec<bool>,
                          hcount: Vec<f64>, valence: Vec<Option<Vec<i64>>>, adj: Vec<Vec<usize>>,
                          edges: Vec<(usize, usize, Option<f64>)>) -> Res {
    let atoms = (0..keys.len()).map(|i| Atom {
        aromatic: aromatic[i], star: star[i], arom_element: arom_el[i], hcount: hcount[i], valence: valence[i].clone(),
    }).collect();
    let inp = Input { keys, atoms, adj, edges };
    py.detach(|| car(&inp)).map(|o| {
        let codes = o.edges.iter().map(|w| match w { Wr::Keep => 0, Wr::Int1 => 1, Wr::Int2 => 2, Wr::F15 => 3 }).collect();
        (o.aromatic, codes, o.kekule_warning)
    })
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pysmiles")?;
    m.add_function(wrap_pyfunction!(correct_aromatic_rings, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}
