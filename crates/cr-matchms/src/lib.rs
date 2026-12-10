//! Rust port of matchms 1.0 `CosineGreedy` / `ModifiedCosineGreedy` scoring
//! (`collect_peak_pairs`, `find_matches`, mergesort-then-reverse ordering,
//! `score_best_matches`). Peaks are given already preprocessed by matchms'
//! own `_process_spectrum_peaks` / `_preprocess_peak_array`.

pub struct Peaks<'a> { pub mz: &'a [f64], pub int: &'a [f64] }

#[derive(Clone, Copy)]
pub struct Params { pub tolerance: f64, pub mz_power: f64, pub intensity_power: f64 }

fn pw(x: f64, p: f64) -> f64 { if p == 0.0 { 1.0 } else if p == 1.0 { x } else { x.powf(p) } }

fn find_matches(a: &[f64], b: &[f64], tol: f64, shift: f64, out: &mut Vec<(usize, usize)>) {
    let mut lowest = 0usize;
    for (i, &mz) in a.iter().enumerate() {
        let lo = mz - tol;
        let hi = mz + tol;
        for j in lowest..b.len() {
            let mz2 = b[j] + shift;
            if mz2 > hi { break; }
            if mz2 < lo { lowest = j + 1; } else { out.push((i, j)); }
        }
    }
}

fn collect(s1: &Peaks, s2: &Peaks, p: &Params, shift: f64, out: &mut Vec<(usize, usize, f64)>) {
    let mut m = Vec::new();
    find_matches(s1.mz, s2.mz, p.tolerance, shift, &mut m);
    for (i, j) in m {
        let a = pw(s1.mz[i], p.mz_power) * pw(s1.int[i], p.intensity_power);
        let b = pw(s2.mz[j], p.mz_power) * pw(s2.int[j], p.intensity_power);
        out.push((i, j, a * b));
    }
}

fn norm(s: &Peaks, p: &Params) -> f64 {
    let mut acc = 0.0;
    for k in 0..s.mz.len() { let v = pw(s.mz[k], p.mz_power) * pw(s.int[k], p.intensity_power); acc += v * v; }
    acc.sqrt()
}

/// Score with the given shifts (0 for cosine; 0 and the precursor
/// difference for modified cosine). Returns (score, matches).
pub fn score(s1: &Peaks, s2: &Peaks, p: &Params, shifts: &[f64]) -> (f64, i64) {
    let mut pairs = Vec::new();
    for &sh in shifts { collect(s1, s2, p, sh, &mut pairs); }
    if pairs.is_empty() { return (0.0, 0); }
    // np.argsort(score, kind="mergesort")[::-1]: stable ascending, reversed
    let mut idx: Vec<usize> = (0..pairs.len()).collect();
    idx.sort_by(|&a, &b| {
        let (x, y) = (pairs[a].2, pairs[b].2);
        x.partial_cmp(&y).unwrap_or_else(|| x.is_nan().cmp(&y.is_nan()))
    });
    idx.reverse();
    let mut used1 = vec![false; s1.mz.len()];
    let mut used2 = vec![false; s2.mz.len()];
    let mut sc = 0.0;
    let mut used = 0i64;
    for k in idx {
        let (i, j, v) = pairs[k];
        if !used1[i] && !used2[j] { sc += v; used1[i] = true; used2[j] = true; used += 1; }
    }
    (sc / (norm(s1, p) * norm(s2, p)), used)
}
